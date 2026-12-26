/* bls_paralel.c — TESS ışık eğrilerinde Box Least Squares (BLS) paralel sürüm.
 * Zorunlu adımlar (Z1-Z4) ve ileri optimizasyonlar (İ1-İ4) derleme bayraklarıyla seçilebilir.
 *
 * Strateji bayrakları (-DSTRATEJI=...):
 *   1: STR_DIS_STATIC    (Z1: dış döngü static)
 *   2: STR_DIS_DINAMIK   (Z1: dış döngü dynamic,1)
 *   3: STR_DIS_GUIDED    (Z1: dış döngü guided)
 *   4: STR_IC_PERIYOT    (Z2-Z3: yalnızca iç periyot döngüsü paralel)
 *   5: STR_IC_ICE        (Z4 alternatif: omp_set_max_active_levels(2) iç içe parallel for)
 *   6: STR_TASKLOOP      (Z4 varsayılan: uyarlamalı yıldız task + periyot taskloop)
 *
 * Ek optimizasyon bayrakları:
 *   -DUSE_SIMD=1             (İ1: katlama ve dallanmasız kutu taramasında #pragma omp simd)
 *   -DUSE_LPT=1              (İ2: tahmini maliyete göre LPT yıldız sıralaması)
 *   -DUSE_PARALEL_DETREND=1  (İ4: kayan medyan detrend paralelleştirmesi)
 *   -DCHUNK=128              (İç döngü dinamik chunk boyutu)
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
#include "bench.h"

#define STR_DIS_STATIC   1
#define STR_DIS_DINAMIK  2
#define STR_DIS_GUIDED   3
#define STR_IC_PERIYOT   4
#define STR_IC_ICE       5
#define STR_TASKLOOP     6

#ifndef STRATEJI
#define STRATEJI STR_TASKLOOP
#endif

#ifndef CHUNK
#define CHUNK 128
#endif

#ifndef USE_SIMD
#define USE_SIMD 1
#endif

#ifndef USE_LPT
#define USE_LPT 1
#endif

#ifndef USE_PARALEL_DETREND
#define USE_PARALEL_DETREND 1
#endif

#ifndef YONTEM_ADI
#define YONTEM_ADI "taskloop_z4"
#endif

/* ------------------------------------------------------------------ veri yapıları */
typedef struct {
    int64_t tic;
    int32_t sektor, n;
    double *t;      /* BTJD, gün */
    float *f;       /* normalize akı */
} Yildiz;

#define MAX_SURE 16
#define SPEKTRUM_YARIM 250      /* spektrum düzeltme penceresi: ±250 frekans */
#define SPEKTRUM_ADIM 16        /* medyan her 16 frekansta bir hesaplanır */

typedef struct {
    double pmin, pmax;          /* gün */
    double kutu_gun;            /* faz kutusu genişliği (gün) */
    double detrend_gun;         /* kayan medyan penceresi (gün) */
    double onbin_gun;           /* 0: önceden binleme yok */
    double qmax;                /* en büyük süre / periyot oranı */
    int nsure;
    int kutu_sure[MAX_SURE];    /* süreler, kutu sayısı olarak */
} Ayar;

typedef struct {
    int64_t tic;
    int sektor, n, n_kullanilan, n_periyot, n_gecis;
    double periyot, t0, sure_saat, derinlik_ppm, snr, sde, sr;
    double derinlik_tek_ppm, derinlik_cift_ppm, ikincil_ppm;
} Aday;

/* Z3: argmax için (değer, indeks) çifti ve kullanıcı tanımlı indirgeme (eşitlikte küçük k kazanır) */
typedef struct {
    double val;
    int idx;
} MaxCift;

static inline MaxCift maxcift_birlestir(MaxCift a, MaxCift b)
{
    if (b.val > a.val || (b.val == a.val && b.idx < a.idx))
        return b;
    return a;
}

#pragma omp declare reduction(argmax : MaxCift : \
    omp_out = maxcift_birlestir(omp_out, omp_in)) \
    initializer(omp_priv = { -INFINITY, 0 })

/* Thread-özel yeniden kullanılabilir çalışma tamponu (false sharing önlemek için dolgulu). */
typedef struct {
    double *S;
    int *C;
    float *det_tp;
    double *med_tp;
    int cap_sc;
    int cap_det;
    char pad[64];
} ThreadBuf;

static inline void tbuf_bls_sagla(ThreadBuf *tb, int need_sc)
{
    if (need_sc > tb->cap_sc) {
        free(tb->S);
        free(tb->C);
        tb->S = malloc((size_t)need_sc * sizeof(double));
        tb->C = malloc((size_t)need_sc * sizeof(int));
        tb->cap_sc = need_sc;
    }
}

static inline float *tbuf_det_sagla(ThreadBuf *tb, int need_det)
{
    if (need_det > tb->cap_det) {
        free(tb->det_tp);
        tb->det_tp = malloc((size_t)need_det * sizeof(float));
        tb->cap_det = need_det;
    }
    return tb->det_tp;
}

static inline double *tbuf_med_sagla(ThreadBuf *tb)
{
    if (!tb->med_tp)
        tb->med_tp = malloc((2 * SPEKTRUM_YARIM + 1) * sizeof(double));
    return tb->med_tp;
}

static inline void tbuf_sil(ThreadBuf *tb)
{
    free(tb->S);
    free(tb->C);
    free(tb->det_tp);
    free(tb->med_tp);
    memset(tb, 0, sizeof *tb);
}

/* ------------------------------------------------------------------ paket okuma */
static Yildiz *paket_oku(const char *yol, int *m_out)
{
    FILE *fp = fopen(yol, "rb");
    if (!fp) { perror(yol); exit(1); }
    char sihir[8]; uint32_t m, rez;
    if (fread(sihir, 1, 8, fp) != 8 || memcmp(sihir, "TESSLCB1", 8) != 0) {
        fprintf(stderr, "%s: TESSLCB1 paketi değil\n", yol); exit(1);
    }
    if (fread(&m, 4, 1, fp) != 1 || fread(&rez, 4, 1, fp) != 1) {
        fprintf(stderr, "başlık okunamadı\n"); exit(1);
    }
    Yildiz *y = calloc(m, sizeof *y);
    for (uint32_t k = 0; k < m; k++) {
        if (fread(&y[k].tic, 8, 1, fp) != 1 || fread(&y[k].sektor, 4, 1, fp) != 1 ||
            fread(&y[k].n, 4, 1, fp) != 1) {
            fprintf(stderr, "yıldız %u başlığı okunamadı\n", k); exit(1);
        }
        y[k].t = malloc((size_t)y[k].n * sizeof(double));
        y[k].f = malloc((size_t)y[k].n * sizeof(float));
        if (fread(y[k].t, sizeof(double), y[k].n, fp) != (size_t)y[k].n ||
            fread(y[k].f, sizeof(float), y[k].n, fp) != (size_t)y[k].n) {
            fprintf(stderr, "yıldız %u verisi eksik\n", k); exit(1);
        }
    }
    fclose(fp);
    *m_out = (int)m;
    return y;
}

/* ------------------------------------------------------------------ detrend */
static float secim(float *a, int n, int k)
{
    int lo = 0, hi = n - 1;
    while (lo < hi) {
        float p = a[(lo + hi) / 2];
        int i = lo, j = hi;
        while (i <= j) {
            while (a[i] < p) i++;
            while (a[j] > p) j--;
            if (i <= j) { float s = a[i]; a[i] = a[j]; a[j] = s; i++; j--; }
        }
        if (k <= j) hi = j; else if (k >= i) lo = i; else return a[k];
    }
    return a[k];
}

static double secim_d(double *a, int n, int k)
{
    int lo = 0, hi = n - 1;
    while (lo < hi) {
        double p = a[(lo + hi) / 2];
        int i = lo, j = hi;
        while (i <= j) {
            while (a[i] < p) i++;
            while (a[j] > p) j--;
            if (i <= j) { double s = a[i]; a[i] = a[j]; a[j] = s; i++; j--; }
        }
        if (k <= j) hi = j; else if (k >= i) lo = i; else return a[k];
    }
    return a[k];
}

#if USE_PARALEL_DETREND
static inline void pencere_araligi(const double *t, int n, int i0, double W, int *lo_out, int *hi_out)
{
    int a = 0, b = n;
    double tgt_lo = t[i0] - 0.5 * W;
    while (a < b) {
        int mid = a + (b - a) / 2;
        if (t[mid] < tgt_lo) a = mid + 1;
        else b = mid;
    }
    int lo = a;

    a = lo; b = n;
    double tgt_hi = t[i0] + 0.5 * W;
    while (a < b) {
        int mid = a + (b - a) / 2;
        if (t[mid] <= tgt_hi) a = mid + 1;
        else b = mid;
    }
    *lo_out = lo;
    *hi_out = a;
}
#endif

/* İ4: Kayan medyan paralel hesaplanır (nt_det > 1 veya p_ic > 1), ardından seri sıkıştırma yapılır. */
static int detrend(const Yildiz *y, double W, double *tt, float *x,
                   int p_ic, int nt_det, ThreadBuf *tbufs)
{
    int n = y->n, m = 0;
    float *tampon = malloc((size_t)n * sizeof(float));

#if USE_PARALEL_DETREND
    if (nt_det > 1 && n >= 4096 && tbufs != NULL) {
        float *ham_v = malloc((size_t)n * sizeof(float));
        #pragma omp taskloop grainsize(1)
        for (int b = 0; b < nt_det; b++) {
            int b0 = (int)((long long)b * n / nt_det);
            int b1 = (int)((long long)(b + 1) * n / nt_det);
            if (b0 >= b1) continue;
            ThreadBuf *tb = &tbufs[omp_get_thread_num()];
            float *tp = tbuf_det_sagla(tb, n);
            int lo = 0, hi = 0;
            pencere_araligi(y->t, n, b0, W, &lo, &hi);
            for (int i = b0; i < b1; i++) {
                while (y->t[lo] < y->t[i] - 0.5 * W) lo++;
                while (hi < n && y->t[hi] <= y->t[i] + 0.5 * W) hi++;
                int w = hi - lo;
                memcpy(tp, y->f + lo, (size_t)w * sizeof(float));
                float med = secim(tp, w, w / 2);
                ham_v[i] = y->f[i] / med - 1.0f;
            }
        }
        for (int i = 0; i < n; i++) {
            if (isfinite(ham_v[i])) { tt[m] = y->t[i]; x[m] = ham_v[i]; m++; }
        }
        free(ham_v);
    } else if (p_ic > 1 && n >= 4096) {
        float *ham_v = malloc((size_t)n * sizeof(float));
        const int blok = 1024;
        int nblok = (n + blok - 1) / blok;
        #pragma omp parallel num_threads(p_ic)
        {
            float *tp = malloc((size_t)n * sizeof(float));
            #pragma omp for schedule(dynamic, 1)
            for (int b = 0; b < nblok; b++) {
                int b0 = b * blok;
                int b1 = b0 + blok < n ? b0 + blok : n;
                int lo = 0, hi = 0;
                pencere_araligi(y->t, n, b0, W, &lo, &hi);
                for (int i = b0; i < b1; i++) {
                    while (y->t[lo] < y->t[i] - 0.5 * W) lo++;
                    while (hi < n && y->t[hi] <= y->t[i] + 0.5 * W) hi++;
                    int w = hi - lo;
                    memcpy(tp, y->f + lo, (size_t)w * sizeof(float));
                    float med = secim(tp, w, w / 2);
                    ham_v[i] = y->f[i] / med - 1.0f;
                }
            }
            free(tp);
        }
        for (int i = 0; i < n; i++) {
            if (isfinite(ham_v[i])) { tt[m] = y->t[i]; x[m] = ham_v[i]; m++; }
        }
        free(ham_v);
    } else {
        int lo = 0, hi = 0;
        for (int i = 0; i < n; i++) {
            while (y->t[lo] < y->t[i] - 0.5 * W) lo++;
            while (hi < n && y->t[hi] <= y->t[i] + 0.5 * W) hi++;
            int w = hi - lo;
            memcpy(tampon, y->f + lo, (size_t)w * sizeof(float));
            float med = secim(tampon, w, w / 2);
            float v = y->f[i] / med - 1.0f;
            if (isfinite(v)) { tt[m] = y->t[i]; x[m] = v; m++; }
        }
    }
#else
    (void)p_ic; (void)nt_det; (void)tbufs;
    int lo = 0, hi = 0;
    for (int i = 0; i < n; i++) {
        while (y->t[lo] < y->t[i] - 0.5 * W) lo++;
        while (hi < n && y->t[hi] <= y->t[i] + 0.5 * W) hi++;
        int w = hi - lo;
        memcpy(tampon, y->f + lo, (size_t)w * sizeof(float));
        float med = secim(tampon, w, w / 2);
        float v = y->f[i] / med - 1.0f;
        if (isfinite(v)) { tt[m] = y->t[i]; x[m] = v; m++; }
    }
#endif

    for (int i = 0; i < m; i++) tampon[i] = fabsf(x[i]);
    float sig = 1.4826f * secim(tampon, m, m / 2);
    int k = 0;
    double toplam = 0.0;
    for (int i = 0; i < m; i++) {
        if (x[i] < 4.0f * sig) {
            tt[k] = tt[i];
            x[k] = x[i];
            toplam += x[i];
            k++;
        }
    }
    float ort = k > 0 ? (float)(toplam / k) : 0.0f;
    for (int i = 0; i < k; i++) x[i] -= ort;
    free(tampon);
    return k;
}

static int onbin(double *tt, float *x, int m, double b)
{
    int k = 0, i = 0;
    while (i < m) {
        double bas = tt[i], st = 0.0, sx = 0.0;
        int c = 0;
        while (i < m && tt[i] < bas + b) { st += tt[i]; sx += x[i]; c++; i++; }
        tt[k] = st / c; x[k] = (float)(sx / c); k++;
    }
    return k;
}

/* ------------------------------------------------------------------ BLS çekirdeği */
static int izgara(const Ayar *a, double taban, double *fmin, double *lnadim)
{
    double pmax = a->pmax < 0.5 * taban ? a->pmax : 0.5 * taban;
    *fmin = 1.0 / pmax;
    *lnadim = log1p(0.5 * a->kutu_gun / taban);
    return (int)floor(log((1.0 / a->pmin) / *fmin) / *lnadim) + 1;
}

/* Tek periyot için BLS. dt[i] = tt[i] - tt[0] önceden hesaplanmış olarak gelir. */
static double bls_periyot(const double * restrict dt, const float * restrict x, int m,
                          double P, const Ayar *a, ThreadBuf *tb,
                          int *j_en, int *d_en, double *s_en, double *r_en)
{
    const double f = 1.0 / P, nbf = P / a->kutu_gun;
    const int nb = (int)ceil(nbf);
    const int kmax = a->kutu_sure[a->nsure - 1];
    double * restrict S = tb->S;
    int * restrict C = tb->C;
    memset(S, 0, (size_t)(nb + kmax + 1) * sizeof(double));
    memset(C, 0, (size_t)(nb + kmax + 1) * sizeof(int));

#if USE_SIMD
    /* İ1: L1 önbelleğe sığan 1024'lük bloklarda faz/kutu indeksi SIMD ile hesaplanır,
     * saçılımlı toplama ayrı döngüde kalır (büyük yıldızlarda L1 önbellek isabeti korunur). */
    int b_blok[1024];
    for (int i0 = 0; i0 < m; i0 += 1024) {
        int len = (m - i0 < 1024) ? (m - i0) : 1024;
        const double * restrict dtp = dt + i0;
        const float * restrict xp = x + i0;
        #pragma omp simd
        for (int i = 0; i < len; i++) {
            double u = dtp[i] * f;
            u -= floor(u);
            int b = (int)(u * nbf);
            b_blok[i] = (b >= nb) ? (nb - 1) : b;
        }
        for (int i = 0; i < len; i++) {
            int idx = b_blok[i] + 1;
            S[idx] += xp[i];
            C[idx] += 1;
        }
    }
#else
    for (int i = 0; i < m; i++) {
        double u = dt[i] * f;
        u -= floor(u);
        int b = (int)(u * nbf);
        if (b >= nb) b = nb - 1;
        S[b + 1] += x[i];
        C[b + 1] += 1;
    }
#endif

    for (int b = 0; b < kmax; b++) { S[nb + 1 + b] = S[1 + b]; C[nb + 1 + b] = C[1 + b]; }
    for (int b = 1; b <= nb + kmax; b++) { S[b] += S[b - 1]; C[b] += C[b - 1]; }

    const double N = (double)m;
    double en = 0.0;
    *j_en = -1;
    for (int d = 0; d < a->nsure; d++) {
        int k = a->kutu_sure[d];
        if (k > a->qmax * nb) break;

#if USE_SIMD
        /* İ1: 64 kutuluk bloklarda bölmesiz, dallanmasız SIMD süzgeci.
         * Blok içinde iyileşme varsa (nadir) skaler güncelleme yapılır (bit düzeyinde seri eşdeğeri). */
        for (int j0 = 0; j0 < nb; j0 += 64) {
            int j1 = j0 + 64 < nb ? j0 + 64 : nb;
            int hit = 0;
            #pragma omp simd reduction(|:hit)
            for (int j = j0; j < j1; j++) {
                double s = S[j + k] - S[j];
                double r = (double)(C[j + k] - C[j]);
                double q = r * (N - r);
                hit |= (s < 0.0) & (r >= 3.0) & (r < N) & (s * s > en * q);
            }
            if (__builtin_expect(hit, 0)) {
                for (int j = j0; j < j1; j++) {
                    double s = S[j + k] - S[j];
                    double r = (double)(C[j + k] - C[j]);
                    if (s < 0.0 && r >= 3.0 && r < N) {
                        double q = r * (N - r);
                        if (s * s > en * q) {
                            en = s * s / q; *j_en = j; *d_en = d; *s_en = s; *r_en = r;
                        }
                    }
                }
            }
        }
#else
        for (int j = 0; j < nb; j++) {
            double s = S[j + k] - S[j];
            double r = (double)(C[j + k] - C[j]);
            if (s < 0.0 && r >= 3.0 && r < N) {
                double q = r * (N - r);
                if (s * s > en * q) {
                    en = s * s / q; *j_en = j; *d_en = d; *s_en = s; *r_en = r;
                }
            }
        }
#endif
    }
    return en;
}

static void ozellikler(const double *tt, const float *x, int m, Aday *c)
{
    const double P = c->periyot, yarim = 0.5 * c->sure_saat / 24.0;
    double sic = 0, sdis = 0, sdis2 = 0, stek = 0, scift = 0, s2 = 0;
    int nic = 0, ndis = 0, ntek = 0, ncift = 0, n2 = 0;
    int nep = (int)((tt[m - 1] - c->t0) / P) + 3;
    char *gor = calloc((size_t)nep + 2, 1);
    for (int i = 0; i < m; i++) {
        double dt = tt[i] - c->t0 + 0.5 * P;
        double ep = floor(dt / P);
        double ph = dt - ep * P - 0.5 * P;
        if (fabs(ph) < yarim) {
            sic += x[i]; nic++;
            int e = (int)ep + 1;
            if (e >= 0 && e < nep + 2) gor[e] = 1;
            if (((long)ep) & 1) { stek += x[i]; ntek++; } else { scift += x[i]; ncift++; }
        } else {
            sdis += x[i]; sdis2 += (double)x[i] * x[i]; ndis++;
            if (fabs(fabs(ph) - 0.5 * P) < yarim) { s2 += x[i]; n2++; }
        }
    }
    double odis = ndis ? sdis / ndis : 0.0;
    double sig = ndis > 1 ? sqrt(fmax(sdis2 / ndis - odis * odis, 0.0)) : 1.0;
    double derin = nic ? odis - sic / nic : 0.0;
    c->derinlik_ppm = 1e6 * derin;
    c->snr = (nic && sig > 0) ? derin / sig * sqrt((double)nic) : 0.0;
    c->derinlik_tek_ppm = ntek ? 1e6 * (odis - stek / ntek) : NAN;
    c->derinlik_cift_ppm = ncift ? 1e6 * (odis - scift / ncift) : NAN;
    c->ikincil_ppm = n2 ? 1e6 * (odis - s2 / n2) : NAN;
    c->n_gecis = 0;
    for (int e = 0; e < nep + 2; e++) c->n_gecis += gor[e];
    free(gor);
}

/* Tek yıldızın tüm işi:
 *   nt_gorev > 1 : Z4 taskloop modu (yıldız içi periyotlar nt_gorev görev bloğuna bölünür)
 *   p_ic > 1     : Z2/Z3 veya Z4 iç-içe parallel for modu
 *   diğer        : tek thread (dış döngüde veya küçük yıldızda) */
static void yildiz_ara_ic(const Yildiz *y, const Ayar *a, Aday *c,
                          int p_ic, int nt_gorev, ThreadBuf *tbufs)
{
    double *tt = malloc((size_t)y->n * sizeof(double));
    float *x = malloc((size_t)y->n * sizeof(float));
    int nt_det = nt_gorev > 1 ? (nt_gorev < 16 ? nt_gorev : 16) : 1;
    int m = detrend(y, a->detrend_gun, tt, x, p_ic, nt_det, tbufs);
    if (a->onbin_gun > 0) m = onbin(tt, x, m, a->onbin_gun);

    /* dt[i] = tt[i] - tt[0] yıldız başına bir kez hesaplanır (milyarlarca çıkarma tasarrufu). */
    double *dt = malloc((size_t)m * sizeof(double));
    double t_ref = tt[0];
    #pragma omp simd
    for (int i = 0; i < m; i++) dt[i] = tt[i] - t_ref;

    memset(c, 0, sizeof *c);
    c->tic = y->tic; c->sektor = y->sektor; c->n = y->n; c->n_kullanilan = m;

    double taban = tt[m - 1] - tt[0], fmin, lnadim;
    int nf = izgara(a, taban, &fmin, &lnadim);
    int kmax = a->kutu_sure[a->nsure - 1];
    int nbmax = (int)ceil(1.0 / fmin / a->kutu_gun) + 1;
    int need_sc = nbmax + kmax + 2;
    double *sr = malloc((size_t)nf * sizeof(double));

    int na = (nf - 1) / SPEKTRUM_ADIM + 1;
    double *med = malloc((size_t)na * sizeof(double));
    double *srd = malloc((size_t)nf * sizeof(double));

    int k_en = 0;
    double top = 0.0, top2 = 0.0;

    if (nt_gorev > 1 && tbufs != NULL) {
        /* Z4 (taskloop): Periyot ızgarası uyarlamalı nt_gorev bloğuna bölünür.
         * Her görev çalışan thread'in hazır tamponunu yeniden kullanır (malloc/free yok). */
        int nblok = nt_gorev < nf ? nt_gorev : nf;
        #pragma omp taskloop grainsize(1)
        for (int b = 0; b < nblok; b++) {
            int b0 = (int)((long long)b * nf / nblok);
            int b1 = (int)((long long)(b + 1) * nf / nblok);
            ThreadBuf *tb = &tbufs[omp_get_thread_num()];
            tbuf_bls_sagla(tb, need_sc);
            for (int k = b0; k < b1; k++) {
                double P = 1.0 / (fmin * exp(k * lnadim));
                int j, d; double s, r;
                sr[k] = sqrt(bls_periyot(dt, x, m, P, a, tb, &j, &d, &s, &r));
            }
        }

        int nqblok = nblok < 16 ? nblok : 16;
        if (nqblok > na) nqblok = na;
        #pragma omp taskloop grainsize(1)
        for (int qb = 0; qb < nqblok; qb++) {
            int q0 = (int)((long long)qb * na / nqblok);
            int q1 = (int)((long long)(qb + 1) * na / nqblok);
            ThreadBuf *tb = &tbufs[omp_get_thread_num()];
            double *tp = tbuf_med_sagla(tb);
            for (int q = q0; q < q1; q++) {
                int k = q * SPEKTRUM_ADIM;
                int lo = k - SPEKTRUM_YARIM < 0 ? 0 : k - SPEKTRUM_YARIM;
                int hi = k + SPEKTRUM_YARIM >= nf ? nf - 1 : k + SPEKTRUM_YARIM;
                memcpy(tp, sr + lo, (size_t)(hi - lo + 1) * sizeof(double));
                med[q] = secim_d(tp, hi - lo + 1, (hi - lo + 1) / 2);
            }
        }

        for (int k = 0; k < nf; k++) {
            int q = k / SPEKTRUM_ADIM;
            double w = (double)(k - q * SPEKTRUM_ADIM) / SPEKTRUM_ADIM;
            srd[k] = sr[k] - (q + 1 < na ? (1.0 - w) * med[q] + w * med[q + 1] : med[q]);
            top += srd[k];
            top2 += srd[k] * srd[k];
            if (srd[k] > srd[k_en]) k_en = k;
        }
    } else if (p_ic > 1) {
        /* Z2 & Z3: İç periyot döngüsü + thread başına tek tampon + declare reduction(argmax). */
        MaxCift en_cift = { -INFINITY, 0 };
        #pragma omp parallel num_threads(p_ic)
        {
            ThreadBuf tb = {0};
            tbuf_bls_sagla(&tb, need_sc);
            #pragma omp for schedule(dynamic, CHUNK)
            for (int k = 0; k < nf; k++) {
                double P = 1.0 / (fmin * exp(k * lnadim));
                int j, d; double s, r;
                sr[k] = sqrt(bls_periyot(dt, x, m, P, a, &tb, &j, &d, &s, &r));
            }

            double *tp = tbuf_med_sagla(&tb);
            #pragma omp for schedule(static)
            for (int q = 0; q < na; q++) {
                int k = q * SPEKTRUM_ADIM;
                int lo = k - SPEKTRUM_YARIM < 0 ? 0 : k - SPEKTRUM_YARIM;
                int hi = k + SPEKTRUM_YARIM >= nf ? nf - 1 : k + SPEKTRUM_YARIM;
                memcpy(tp, sr + lo, (size_t)(hi - lo + 1) * sizeof(double));
                med[q] = secim_d(tp, hi - lo + 1, (hi - lo + 1) / 2);
            }
            tbuf_sil(&tb);

            #pragma omp for reduction(+:top, top2) reduction(argmax:en_cift) schedule(static)
            for (int k = 0; k < nf; k++) {
                int q = k / SPEKTRUM_ADIM;
                double w = (double)(k - q * SPEKTRUM_ADIM) / SPEKTRUM_ADIM;
                double v = sr[k] - (q + 1 < na ? (1.0 - w) * med[q] + w * med[q + 1] : med[q]);
                srd[k] = v;
                top += v;
                top2 += v * v;
                MaxCift aday_cift = { v, k };
                en_cift = maxcift_birlestir(en_cift, aday_cift);
            }
        }
        k_en = en_cift.idx;
    } else {
        /* Tek thread yolu (dış döngüde veya küçük yıldız task'inde) */
        ThreadBuf yerel = {0};
        ThreadBuf *tb = tbufs ? &tbufs[omp_get_thread_num()] : &yerel;
        tbuf_bls_sagla(tb, need_sc);
        for (int k = 0; k < nf; k++) {
            double P = 1.0 / (fmin * exp(k * lnadim));
            int j, d; double s, r;
            sr[k] = sqrt(bls_periyot(dt, x, m, P, a, tb, &j, &d, &s, &r));
        }

        double *tp = tbuf_med_sagla(tb);
        for (int q = 0; q < na; q++) {
            int k = q * SPEKTRUM_ADIM;
            int lo = k - SPEKTRUM_YARIM < 0 ? 0 : k - SPEKTRUM_YARIM;
            int hi = k + SPEKTRUM_YARIM >= nf ? nf - 1 : k + SPEKTRUM_YARIM;
            memcpy(tp, sr + lo, (size_t)(hi - lo + 1) * sizeof(double));
            med[q] = secim_d(tp, hi - lo + 1, (hi - lo + 1) / 2);
        }

        for (int k = 0; k < nf; k++) {
            int q = k / SPEKTRUM_ADIM;
            double w = (double)(k - q * SPEKTRUM_ADIM) / SPEKTRUM_ADIM;
            srd[k] = sr[k] - (q + 1 < na ? (1.0 - w) * med[q] + w * med[q + 1] : med[q]);
            top += srd[k];
            top2 += srd[k] * srd[k];
            if (srd[k] > srd[k_en]) k_en = k;
        }
        if (!tbufs) tbuf_sil(&yerel);
    }
    free(med);

    double ort = top / nf, std = sqrt(fmax(top2 / nf - ort * ort, 1e-30));

    ThreadBuf yerel_son = {0};
    ThreadBuf *tb_son = tbufs ? &tbufs[omp_get_thread_num()] : &yerel_son;
    tbuf_bls_sagla(tb_son, need_sc);
    double P = 1.0 / (fmin * exp(k_en * lnadim));
    int j, d; double s, r;
    bls_periyot(dt, x, m, P, a, tb_son, &j, &d, &s, &r);
    if (!tbufs) tbuf_sil(&yerel_son);

    if (j < 0) { j = 0; d = 0; }
    int kk = a->kutu_sure[d];
    c->periyot = P;
    c->sure_saat = kk * a->kutu_gun * 24.0;
    c->t0 = tt[0] + (j + 0.5 * kk) * a->kutu_gun;
    c->sr = sr[k_en];
    c->sde = (srd[k_en] - ort) / std;
    c->n_periyot = nf;
    ozellikler(tt, x, m, c);

    free(sr); free(srd); free(dt); free(tt); free(x);
}

/* ------------------------------------------------------------------ tüm paket */
typedef struct { const Yildiz *y; int m; const Ayar *a; Aday *c; } Is;

#if USE_LPT || STRATEJI == STR_IC_ICE || STRATEJI == STR_TASKLOOP
static double yildiz_maliyet(const Yildiz *y)
{
    double taban = y->n > 1 ? (y->t[y->n - 1] - y->t[0]) : 1.0;
    return (double)y->n * (taban > 1.0 ? taban : 1.0);
}
#endif

#if USE_LPT
static const Yildiz *g_lpt_y = NULL;
static int lpt_karsilastir(const void *pa, const void *pb)
{
    int ia = *(const int *)pa;
    int ib = *(const int *)pb;
    double ma = yildiz_maliyet(&g_lpt_y[ia]);
    double mb = yildiz_maliyet(&g_lpt_y[ib]);
    if (mb > ma) return 1;
    if (mb < ma) return -1;
    return ia - ib;
}
#endif

static void hepsini_isle(void *arg)
{
    Is *is = arg;
    int m = is->m;
    if (m <= 0) return;

    int *sirali = malloc((size_t)m * sizeof(int));
    for (int i = 0; i < m; i++) sirali[i] = i;

#if USE_LPT
    g_lpt_y = is->y;
    qsort(sirali, (size_t)m, sizeof(int), lpt_karsilastir);
#endif

    int p_max = omp_get_max_threads();
    if (p_max < 1) p_max = 1;

#if STRATEJI == STR_DIS_STATIC
    ThreadBuf *tbufs = calloc((size_t)p_max, sizeof(ThreadBuf));
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < m; i++) {
        int idx = sirali[i];
        yildiz_ara_ic(&is->y[idx], is->a, &is->c[idx], 1, 1, tbufs);
    }
    for (int t = 0; t < p_max; t++) tbuf_sil(&tbufs[t]);
    free(tbufs);

#elif STRATEJI == STR_DIS_DINAMIK
    ThreadBuf *tbufs = calloc((size_t)p_max, sizeof(ThreadBuf));
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < m; i++) {
        int idx = sirali[i];
        yildiz_ara_ic(&is->y[idx], is->a, &is->c[idx], 1, 1, tbufs);
    }
    for (int t = 0; t < p_max; t++) tbuf_sil(&tbufs[t]);
    free(tbufs);

#elif STRATEJI == STR_DIS_GUIDED
    ThreadBuf *tbufs = calloc((size_t)p_max, sizeof(ThreadBuf));
    #pragma omp parallel for schedule(guided)
    for (int i = 0; i < m; i++) {
        int idx = sirali[i];
        yildiz_ara_ic(&is->y[idx], is->a, &is->c[idx], 1, 1, tbufs);
    }
    for (int t = 0; t < p_max; t++) tbuf_sil(&tbufs[t]);
    free(tbufs);

#elif STRATEJI == STR_IC_PERIYOT
    for (int i = 0; i < m; i++) {
        int idx = sirali[i];
        yildiz_ara_ic(&is->y[idx], is->a, &is->c[idx], p_max, 1, NULL);
    }

#elif STRATEJI == STR_IC_ICE
    /* Z4 alternatif: baskın ağır yıldız varsa dış ekip daraltılır, iç ekibe çekirdek ayrılır. */
    double w_top = 0.0, w_max = 0.0;
    for (int i = 0; i < m; i++) {
        double w = yildiz_maliyet(&is->y[i]);
        w_top += w;
        if (w > w_max) w_max = w;
    }
    int p_dis = m < p_max ? m : p_max;
    if (w_top > 0.0 && w_max / w_top > 1.0 / p_max) {
        int hedef_ic = (int)ceil((w_max / w_top) * p_max);
        if (hedef_ic < 1) hedef_ic = 1;
        if (hedef_ic > p_max) hedef_ic = p_max;
        p_dis = p_max / hedef_ic;
        if (p_dis < 1) p_dis = 1;
        if (p_dis > m) p_dis = m;
    }
    int p_ic = p_max / p_dis;
    if (p_ic < 1) p_ic = 1;
    omp_set_max_active_levels(2);
    #pragma omp parallel for schedule(dynamic, 1) num_threads(p_dis)
    for (int i = 0; i < m; i++) {
        int idx = sirali[i];
        yildiz_ara_ic(&is->y[idx], is->a, &is->c[idx], p_ic, 1, NULL);
    }

#elif STRATEJI == STR_TASKLOOP
    /* Z4 (varsayılan): Tek paralel ekip içinde uyarlamalı task + taskloop.
     * - Küçük yıldızlarda (iş payı <= 0.5/p) iç taskloop açılmaz (G1 ve 718 yıldızlı TESS'te sıfır ek yük).
     * - Ağır yıldızlarda (G2 dev yıldızı, G3) periyotlar ~6*p*pay bloğa bölünür;
     *   toplam görev sayısı libgomp'un 64*p kısıtlama eşiğinin çok altında kalır. */
    double *w_dizi = malloc((size_t)m * sizeof(double));
    double w_top = 0.0;
    for (int i = 0; i < m; i++) {
        w_dizi[i] = yildiz_maliyet(&is->y[i]);
        w_top += w_dizi[i];
    }
    ThreadBuf *tbufs = calloc((size_t)p_max, sizeof(ThreadBuf));
    #pragma omp parallel
    {
        int p = omp_get_num_threads();
        #pragma omp single nowait
        {
            for (int i = 0; i < m; i++) {
                int idx = sirali[i];
                double pay = w_top > 0.0 ? (w_dizi[idx] / w_top) : (1.0 / m);
                int nt = 1;
                if (p > 1 && pay > 0.5 / p) {
                    nt = (int)ceil(pay * 6.0 * p);
                    if (nt < 2) nt = 2;
                    if (nt > 6 * p) nt = 6 * p;
                }
                #pragma omp task firstprivate(idx, nt)
                {
                    yildiz_ara_ic(&is->y[idx], is->a, &is->c[idx], 1, nt, tbufs);
                }
            }
        }
    }
    for (int t = 0; t < p_max; t++) tbuf_sil(&tbufs[t]);
    free(tbufs);
    free(w_dizi);
#endif

    free(sirali);
}

/* ------------------------------------------------------------------ çıktı ve karşılaştırma */
static void csv_yaz(const char *yol, const Aday *c, int m)
{
    FILE *fp = fopen(yol, "w");
    if (!fp) { perror(yol); exit(1); }
    fprintf(fp, "tic,sektor,n,n_kullanilan,n_periyot,periyot_g,t0_btjd,sure_saat,derinlik_ppm,snr,sde,sr,"
                "n_gecis,derinlik_tek_ppm,derinlik_cift_ppm,ikincil_ppm\n");
    for (int k = 0; k < m; k++)
        fprintf(fp, "%lld,%d,%d,%d,%d,%.7f,%.5f,%.2f,%.1f,%.2f,%.4f,%.9g,%d,%.1f,%.1f,%.1f\n",
                (long long)c[k].tic, c[k].sektor, c[k].n, c[k].n_kullanilan, c[k].n_periyot,
                c[k].periyot, c[k].t0, c[k].sure_saat, c[k].derinlik_ppm, c[k].snr, c[k].sde, c[k].sr,
                c[k].n_gecis, c[k].derinlik_tek_ppm, c[k].derinlik_cift_ppm, c[k].ikincil_ppm);
    fclose(fp);
}

static int ref_karsilastir(const char *yol, const Aday *c, int m)
{
    FILE *fp = fopen(yol, "r");
    if (!fp) { perror(yol); return 0; }
    char satir[1024];
    if (!fgets(satir, sizeof satir, fp)) { fclose(fp); return 0; }
    int k = 0, hata = 0;
    while (fgets(satir, sizeof satir, fp) && k < m) {
        long long tic; int sek, n, nk, np; double P, t0, D, dp, snr, sde, sr;
        if (sscanf(satir, "%lld,%d,%d,%d,%d,%lf,%lf,%lf,%lf,%lf,%lf,%lf", &tic, &sek, &n, &nk, &np,
                   &P, &t0, &D, &dp, &snr, &sde, &sr) != 12) continue;
        const Aday *a = &c[k++];
        int ok = (tic == a->tic) &&
                 (fabs(P - a->periyot) / P < 1e-6 || fabs(sr - a->sr) / sr < 1e-6) &&
                 fabs(sde - a->sde) < 1e-3;
        if (!ok) {
            if (hata < 5) fprintf(stderr, "uyumsuz: TIC %lld ref P=%.6f SDE=%.3f, bu P=%.6f SDE=%.3f\n",
                                  tic, P, sde, a->periyot, a->sde);
            hata++;
        }
    }
    fclose(fp);
    if (k != m) { fprintf(stderr, "referansta %d satır, bu koşuda %d yıldız\n", k, m); return 0; }
    fprintf(stderr, "referansla karşılaştırma: %d/%d yıldız uyumlu\n", m - hata, m);
    return hata == 0;
}

/* ------------------------------------------------------------------ main */
static void kullanim(const char *p)
{
    fprintf(stderr,
        "Kullanım: %s -i paket.lcb -o adaylar.csv [seçenekler]\n"
        "  --pmin G        en kısa periyot, gün (0.5)\n"
        "  --pmax G        en uzun periyot, gün (13; en çok taban/2)\n"
        "  --kutu DK       faz kutusu genişliği, dakika (15)\n"
        "  --detrend G     kayan medyan penceresi, gün (0.75)\n"
        "  --onbin DK      önceden binleme genişliği, dakika (0 = kapalı)\n"
        "  --olc           bench.h ile ölç (1 ısınma + 5 tekrar), BENCH_CSV'ye kaydet\n"
        "  --ref DOSYA     sonucu referans CSV ile karşılaştır (dogru sütunu)\n", p);
    exit(1);
}

int main(int argc, char **argv)
{
    const char *giris = NULL, *cikis = NULL, *ref = NULL;
    int olc = 0;
    Ayar a = { .pmin = 0.5, .pmax = 13.0, .kutu_gun = 15.0 / 1440, .detrend_gun = 0.75,
               .onbin_gun = 0.0, .qmax = 0.15 };
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-i") && i + 1 < argc) giris = argv[++i];
        else if (!strcmp(argv[i], "-o") && i + 1 < argc) cikis = argv[++i];
        else if (!strcmp(argv[i], "--ref") && i + 1 < argc) ref = argv[++i];
        else if (!strcmp(argv[i], "--pmin") && i + 1 < argc) a.pmin = atof(argv[++i]);
        else if (!strcmp(argv[i], "--pmax") && i + 1 < argc) a.pmax = atof(argv[++i]);
        else if (!strcmp(argv[i], "--kutu") && i + 1 < argc) a.kutu_gun = atof(argv[++i]) / 1440;
        else if (!strcmp(argv[i], "--detrend") && i + 1 < argc) a.detrend_gun = atof(argv[++i]);
        else if (!strcmp(argv[i], "--onbin") && i + 1 < argc) a.onbin_gun = atof(argv[++i]) / 1440;
        else if (!strcmp(argv[i], "--olc")) olc = 1;
        else kullanim(argv[0]);
    }
    if (!giris || !cikis) kullanim(argv[0]);

    const double saat[] = { 1.0, 1.5, 2.0, 3.0, 4.5, 6.0 };
    a.nsure = 0;
    for (int d = 0; d < 6; d++) {
        int k = (int)lround(saat[d] / 24.0 / a.kutu_gun);
        if (k < 1) k = 1;
        if (a.nsure == 0 || k > a.kutu_sure[a.nsure - 1]) a.kutu_sure[a.nsure++] = k;
    }

    int m;
    Yildiz *y = paket_oku(giris, &m);
    long long npt = 0;
    for (int k = 0; k < m; k++) npt += y[k].n;
    fprintf(stderr, "%s: %d yıldız, %lld nokta, p = %d\n", giris, m, npt, omp_get_max_threads());

    Aday *c = calloc(m, sizeof *c);
    Is is = { y, m, &a, c };
    double sure;
    if (olc) {
        sure = bench_olc(hepsini_isle, &is);
    } else {
        double t0 = omp_get_wtime();
        hepsini_isle(&is);
        sure = omp_get_wtime() - t0;
    }
    csv_yaz(cikis, c, m);
    int dogru = ref ? ref_karsilastir(ref, c, m) : 1;
    fprintf(stderr, "süre: %.3f s  (%.2f yıldız/s)\n", sure, m / sure);

    if (olc) {
        const char *ad = strrchr(giris, '/');
        ad = ad ? ad + 1 : giris;
        bench_kaydet("kolektif_otegezegen", YONTEM_ADI, ad, sure, "yildiz/s", m / sure, dogru);
    }
    for (int k = 0; k < m; k++) { free(y[k].t); free(y[k].f); }
    free(y); free(c);
    return dogru ? 0 : 2;
}
