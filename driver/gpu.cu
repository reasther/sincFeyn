/* gpu.cu -- host side of the CUDA back end.  The double half of a batch of lattice nodes runs on the
 * device; eval.c does the |.|-sum test and the double-double fallback on the host.  Two slots, each with
 * its own stream and buffers, so the driver can prepare and finish one batch while the other computes:
 *   gpu_submit(slot, ...)   pack the nodes (int16), copy, launch, copy back: returns at once
 *   gpu_wait(slot, ...)     wait for that slot; f w and sum|terms| w in pinned host buffers
 * SINCQED_GPU=0 turns the GPU off (CPU path), SINCQED_GPU=d picks device d-1 (default: device 0). */
#include <cuda_runtime.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
#include "gpu.h"

extern "C" const sq_gpu_t *GPU_ALL[];          /* build/gpu/registry.c */

#define CK(x) do { cudaError_t e_ = (x); if(e_ != cudaSuccess){ fprintf(stderr, "CUDA error %s at %s:%d: %s\n", #x, __FILE__, __LINE__, cudaGetErrorString(e_)); exit(3); } } while(0)

static int ON = -1, DEV = 0, D_, K_; static double H_;
static double TSEL, TEVAL, TSYNC; static int TIMON = -1;     /* device ms in selection+compaction / evaluation; host s waiting for the selection */
static const sq_gpu_t *CUR;
static double *dEX; static long nEX;
typedef struct {
    cudaStream_t st; cudaEvent_t ev; long cap, n;
    short *hK, *dK; unsigned char *hS, *dS; double *hF, *hA, *dF, *dA;
    /* the predictor path (gpu_submit_pred): per cell tier, count, offset; per child flag, orbit size; compacted index, tier, orbit */
    long pcap, pnc; unsigned char *hTp, *dTp, *dFl, *dMw, *hTe, *dTe, *hMo, *dMo; int *dCnt, *hCnt, *dOff, *hOff;
    unsigned *dIx, *hIx; unsigned long long *dNsk, *hNsk;
    cudaEvent_t t0, t1, t2; int tim;                      /* SINCQED_TIMING: selection and evaluation on the device */
} slot_t;
static slot_t SL[2];
static char INFO[256];

static int init(void){
    if(ON >= 0) return ON;
    const char *e = getenv("SINCQED_GPU"); ON = 0;
    if(e && !strcmp(e, "0")) return 0;
    int nd = 0; if(cudaGetDeviceCount(&nd) != cudaSuccess || nd == 0) return 0;
    DEV = e && atoi(e) > 0 ? atoi(e) - 1 : 0; if(DEV >= nd) DEV = 0;
    CK(cudaSetDevice(DEV));
    cudaDeviceProp p; CK(cudaGetDeviceProperties(&p, DEV));
    snprintf(INFO, sizeof INFO, "%s (sm_%d%d, %d SMs)", p.name, p.major, p.minor, p.multiProcessorCount);
    for(int b = 0; b < 2; b++){ CK(cudaStreamCreateWithFlags(&SL[b].st, cudaStreamNonBlocking)); CK(cudaEventCreateWithFlags(&SL[b].ev, cudaEventDisableTiming)); }
    return ON = 1;
}

static void reserve(slot_t *s, long n){
    if(n <= s->cap) return;
    if(s->cap){ CK(cudaFreeHost(s->hK)); CK(cudaFree(s->dK)); CK(cudaFreeHost(s->hS)); CK(cudaFree(s->dS));
                CK(cudaFreeHost(s->hF)); CK(cudaFree(s->dF)); CK(cudaFreeHost(s->hA)); CK(cudaFree(s->dA)); }
    long c = 1L << 16; while(c < n) c <<= 1; s->cap = c;
    CK(cudaMallocHost(&s->hK, c*16*sizeof(short))); CK(cudaMalloc(&s->dK, c*16*sizeof(short)));
    CK(cudaMallocHost(&s->hS, c)); CK(cudaMalloc(&s->dS, c));
    CK(cudaMallocHost(&s->hF, c*sizeof(double))); CK(cudaMalloc(&s->dF, c*sizeof(double)));
    CK(cudaMallocHost(&s->hA, c*sizeof(double))); CK(cudaMalloc(&s->dA, c*sizeof(double)));
}

const char *gpu_info(void){ return ON == 1 ? INFO : "off"; }

int gpu_setup(const char *name, int D, const double *EX, int K, double H){
    CUR = NULL;
    if(!init()) return 0;
    for(int i = 0; GPU_ALL[i]; i++) if(!strcmp(GPU_ALL[i]->name, name)){ CUR = GPU_ALL[i]; break; }
    if(!CUR) return 0;
    if(CUR->D != D){ fprintf(stderr, "gpu: %s has D=%d, expected %d\n", name, CUR->D, D); exit(3); }
    D_ = D; K_ = K; H_ = H;
    CK(cudaDeviceSynchronize());
    if(nEX < 2*K + 1){ if(dEX) CK(cudaFree(dEX)); nEX = 2*K + 1; CK(cudaMalloc(&dEX, nEX*sizeof(double))); }
    CK(cudaMemcpy(dEX, EX, (2*K + 1)*sizeof(double), cudaMemcpyHostToDevice));
    return 1;
}

/* n nodes k[i*stride + d]; skip may be NULL (all |.| sums) */
void gpu_submit(int slot, long n, const int *k, int stride, const unsigned char *skip){
    slot_t *s = &SL[slot]; reserve(s, n); s->n = n;
    if(n <= 0) return;
    short *hk = s->hK; int D = D_;
    #pragma omp parallel for schedule(static)
    for(long i = 0; i < n; i++) for(int d = 0; d < D; d++) hk[i*D + d] = (short)k[i*stride + d];
    CK(cudaMemcpyAsync(s->dK, hk, n*D*sizeof(short), cudaMemcpyHostToDevice, s->st));
    if(skip){ memcpy(s->hS, skip, n); CK(cudaMemcpyAsync(s->dS, s->hS, n, cudaMemcpyHostToDevice, s->st)); }
    CUR->launch(s->st, n, s->dK, skip ? s->dS : NULL, dEX, K_, H_, s->dF, s->dA, 0, 0, NULL);
    CK(cudaGetLastError());
    CK(cudaMemcpyAsync(s->hF, s->dF, n*sizeof(double), cudaMemcpyDeviceToHost, s->st));
    CK(cudaMemcpyAsync(s->hA, s->dA, n*sizeof(double), cudaMemcpyDeviceToHost, s->st));
    CK(cudaEventRecord(s->ev, s->st));
}

void gpu_submit_cells(int slot, long nc, const int *cells, int stride, const unsigned char *skip, int st){
    slot_t *s = &SL[slot]; long n = nc << D_; reserve(s, n); s->n = n;
    if(nc <= 0) return;
    short *hk = s->hK; int D = D_;
    #pragma omp parallel for schedule(static)
    for(long c = 0; c < nc; c++) for(int d = 0; d < D; d++) hk[c*D + d] = (short)cells[c*stride + d];
    CK(cudaMemcpyAsync(s->dK, hk, nc*D*sizeof(short), cudaMemcpyHostToDevice, s->st));
    if(skip){ memcpy(s->hS, skip, nc); CK(cudaMemcpyAsync(s->dS, s->hS, nc, cudaMemcpyHostToDevice, s->st)); }
    CUR->launch(s->st, n, s->dK, skip ? s->dS : NULL, dEX, K_, H_, s->dF, s->dA, 1, st, NULL);
    CK(cudaGetLastError());
    CK(cudaMemcpyAsync(s->hF, s->dF, n*sizeof(double), cudaMemcpyDeviceToHost, s->st));
    CK(cudaMemcpyAsync(s->hA, s->dA, n*sizeof(double), cudaMemcpyDeviceToHost, s->st));
    CK(cudaEventRecord(s->ev, s->st));
}

/* fw = f w, abw = sum|terms| w (0 where skipped); valid until the slot's next submit */
void gpu_wait(int slot, const double **fw, const double **abw){
    slot_t *s = &SL[slot];
    if(s->n > 0) CK(cudaEventSynchronize(s->ev));
    *fw = s->hF; *abw = s->hA;
}

/* ---- the predictor on the GPU (see gpu.h) ---- */
#define PG_MAXD 16
typedef struct { unsigned long long k; float v; unsigned char t; } pslot_t;   /* = sum.c's vslot_t (16 bytes) */
static pslot_t *dVS; static long VSCAP_, VSALLOC;
static __constant__ int cSYG[64*PG_MAXD]; static int NG_ = 1;

int gpu_pred_upload(const void *vs, long vcap, int ng, const int *syg, int nd){
    if(ON != 1 || !CUR || D_ > 10 || ng > 64 || vcap <= 0) return 0;
    if(vcap > VSALLOC){
        if(dVS) CK(cudaFree(dVS)); dVS = NULL; VSALLOC = 0;
        if(cudaMalloc(&dVS, vcap*sizeof(pslot_t)) != cudaSuccess){ cudaGetLastError(); dVS = NULL; return 0; }
        VSALLOC = vcap;
    }
    CK(cudaDeviceSynchronize());
    CK(cudaMemcpy(dVS, vs, vcap*sizeof(pslot_t), cudaMemcpyHostToDevice)); VSCAP_ = vcap;
    int t[64*PG_MAXD]; memset(t, 0, sizeof t);
    for(int g = 0; g < ng; g++) for(int i = 0; i < D_; i++) t[g*PG_MAXD + i] = syg[g*nd + i];
    CK(cudaMemcpyToSymbol(cSYG, t, sizeof t)); NG_ = ng;
    return 1;
}

__device__ static unsigned long long pg_hash(const int *k, int D){     /* = vhash() in sum.c */
    unsigned long long y = 0x9E3779B97F4A7C15ULL;
    for(int i = 0; i < D; i++){ y ^= (unsigned long long)(unsigned)k[i] + 0x9E3779B97F4A7C15ULL + (y << 6) + (y >> 2); y *= 0xBF58476D1CE4E5B9ULL; }
    return y | 1;
}
__device__ static int pg_symw(const int *k, int D, int ng){            /* = symw() in sum.c */
    int stab = 1;
    for(int g = 1; g < ng; g++){
        int c = 0; for(int i = 0; i < D && !c; i++){ int a = k[i], b = k[cSYG[g*PG_MAXD + i]]; if(a != b) c = a < b ? -1 : 1; }
        if(c > 0) return 0; if(!c) stab++;
    }
    return ng/stab;
}
/* one block per cell, one thread per child b (blockDim = 2^D): the prediction of prep_cell() */
__global__ void pg_select(const short *cells, const unsigned char *tp, int D, int st, int K, double thr, double pred,
                          int esok, int ng, const pslot_t *VS, long vcap, unsigned char *fl, unsigned char *mwo,
                          int *cnt, unsigned long long *nsk){
    extern __shared__ double sh[];
    __shared__ int kp[PG_MAXD], nkeep, nskip;
    const int n = 1 << D; double *s0 = sh, *s1 = sh + n, *s2 = sh + 2*n;
    long c = blockIdx.x; int b = threadIdx.x;
    if(b < D) kp[b] = cells[c*D + b];
    if(b == 0){ nkeep = 0; nskip = 0; }
    __syncthreads();
    int k[PG_MAXD];
    for(int d = 0; d < D; d++) k[d] = kp[d] - (((b >> d) & 1) ? 2*st : 0);
    unsigned long long y = pg_hash(k, D); long i = (long)__umul64hi(y, (unsigned long long)vcap); int f = 0; double lv = 0;   /* = vpos() in sum.c */
    for(;;){ unsigned long long q = VS[i].k; if(!q) break; if(q == y){ lv = VS[i].v; f = 1 + VS[i].t; break; } if(++i == vcap) i = 0; }
    double v = f ? exp(lv) : thr;
    s0[b] = v; if(esok){ s1[b] = f >= 2 ? v : 10*thr; s2[b] = f >= 3 ? v : 100*thr; }
    __syncthreads();
    for(int d = 0; d < D; d++){
        if((b >> d) & 1){ s0[b] += s0[b ^ (1 << d)]; if(esok){ s1[b] += s1[b ^ (1 << d)]; s2[b] += s2[b ^ (1 << d)]; } }
        __syncthreads();
    }
    double dv = (double)(1 << __popc(b)), p0 = s0[b]/dv;
    int ok = 1;
    for(int d = 0; d < D; d++){ k[d] = kp[d] - (((b >> d) & 1) ? st : 0); if(k[d] < -K) ok = 0; }
    int mw = ok ? (ng > 1 ? pg_symw(k, D, ng) : 1) : 0, keep = 0, te = tp[c];
    if(mw){
        if(p0 < pred*thr) atomicAdd(&nskip, 1);
        else { keep = 1;
            if(esok){ double p1 = s1[b]/dv, p2 = s2[b]/dv; int tq = (p1 >= pred*10*thr) + (p1 >= pred*10*thr && p2 >= pred*100*thr); if(tq < te) te = tq; } }
    }
    fl[(c << D) | b] = (unsigned char)(keep ? 1 + te : 0); mwo[(c << D) | b] = (unsigned char)mw;
    if(keep) atomicAdd(&nkeep, 1);
    __syncthreads();
    if(b == 0){ cnt[c] = nkeep; if(nskip) atomicAdd(nsk, (unsigned long long)nskip); }
}
/* the kept children in (cell, b) order: index, tier, orbit size */
__global__ void pg_compact(int D, const unsigned char *fl, const unsigned char *mwo, const int *off,
                           unsigned *ix, unsigned char *te, unsigned char *mo){
    __shared__ int sc[1024];
    const int n = 1 << D; long c = blockIdx.x; int b = threadIdx.x; long j = (c << D) | b;
    int f = fl[j] != 0; sc[b] = f;
    __syncthreads();
    for(int o = 1; o < n; o <<= 1){ int t = b >= o ? sc[b - o] : 0; __syncthreads(); sc[b] += t; __syncthreads(); }
    if(f){ long p = off[c] + sc[b] - 1; ix[p] = (unsigned)j; te[p] = (unsigned char)(fl[j] - 1); mo[p] = mwo[j]; }
}

static void preserve(slot_t *s, long nc){
    long n = nc << D_;
    if(nc <= s->pcap) return;
    if(s->pcap){ CK(cudaFreeHost(s->hTp)); CK(cudaFree(s->dTp)); CK(cudaFree(s->dFl)); CK(cudaFree(s->dMw));
                 CK(cudaFreeHost(s->hTe)); CK(cudaFree(s->dTe)); CK(cudaFreeHost(s->hMo)); CK(cudaFree(s->dMo));
                 CK(cudaFree(s->dCnt)); CK(cudaFreeHost(s->hCnt)); CK(cudaFree(s->dOff)); CK(cudaFreeHost(s->hOff));
                 CK(cudaFree(s->dIx)); CK(cudaFreeHost(s->hIx)); CK(cudaFree(s->dNsk)); CK(cudaFreeHost(s->hNsk)); }
    s->pcap = nc;
    CK(cudaMallocHost(&s->hTp, nc)); CK(cudaMalloc(&s->dTp, nc));
    CK(cudaMalloc(&s->dFl, n)); CK(cudaMalloc(&s->dMw, n));
    CK(cudaMallocHost(&s->hTe, n)); CK(cudaMalloc(&s->dTe, n)); CK(cudaMallocHost(&s->hMo, n)); CK(cudaMalloc(&s->dMo, n));
    CK(cudaMalloc(&s->dCnt, nc*sizeof(int))); CK(cudaMallocHost(&s->hCnt, nc*sizeof(int)));
    CK(cudaMalloc(&s->dOff, nc*sizeof(int))); CK(cudaMallocHost(&s->hOff, nc*sizeof(int)));
    CK(cudaMalloc(&s->dIx, n*sizeof(unsigned))); CK(cudaMallocHost(&s->hIx, n*sizeof(unsigned)));
    CK(cudaMalloc(&s->dNsk, sizeof(unsigned long long))); CK(cudaMallocHost(&s->hNsk, sizeof(unsigned long long)));
}

void gpu_submit_pred(int slot, long nc, const int *cells, int stride, const unsigned char *skip, const unsigned char *tp,
                     int st, double thr, double pred, int esok){
    slot_t *s = &SL[slot]; s->pnc = nc; s->n = 0;
    if(nc <= 0) return;
    reserve(s, nc << D_); preserve(s, nc);
    short *hk = s->hK; int D = D_;
    #pragma omp parallel for schedule(static)
    for(long c = 0; c < nc; c++) for(int d = 0; d < D; d++) hk[c*D + d] = (short)cells[c*stride + d];
    memcpy(s->hS, skip, nc); memcpy(s->hTp, tp, nc);
    CK(cudaMemcpyAsync(s->dK, hk, nc*D*sizeof(short), cudaMemcpyHostToDevice, s->st));
    CK(cudaMemcpyAsync(s->dS, s->hS, nc, cudaMemcpyHostToDevice, s->st));
    CK(cudaMemcpyAsync(s->dTp, s->hTp, nc, cudaMemcpyHostToDevice, s->st));
    CK(cudaMemsetAsync(s->dNsk, 0, sizeof(unsigned long long), s->st));
    int nt = 1 << D;
    if(TIMON < 0) TIMON = getenv("SINCQED_TIMING") != NULL;
    if(TIMON && !s->tim){ CK(cudaEventCreate(&s->t0)); CK(cudaEventCreate(&s->t1)); CK(cudaEventCreate(&s->t2)); s->tim = 1; }
    if(TIMON) CK(cudaEventRecord(s->t0, s->st));
    pg_select<<<(unsigned)nc, nt, 3*nt*sizeof(double), s->st>>>(s->dK, s->dTp, D, st, K_, thr, pred, esok, NG_, dVS, VSCAP_,
                                                               s->dFl, s->dMw, s->dCnt, s->dNsk);
    CK(cudaGetLastError());
    /* the offsets on the host (nc is a few thousand): this waits for the selection of this block only */
    CK(cudaMemcpyAsync(s->hCnt, s->dCnt, nc*sizeof(int), cudaMemcpyDeviceToHost, s->st));
    CK(cudaMemcpyAsync(s->hNsk, s->dNsk, sizeof(unsigned long long), cudaMemcpyDeviceToHost, s->st));
    { double w0 = TIMON ? omp_get_wtime() : 0; CK(cudaStreamSynchronize(s->st)); if(TIMON) TSYNC += omp_get_wtime() - w0; }
    long tot = 0; for(long c = 0; c < nc; c++){ s->hOff[c] = (int)tot; tot += s->hCnt[c]; }
    s->n = tot;
    CK(cudaMemcpyAsync(s->dOff, s->hOff, nc*sizeof(int), cudaMemcpyHostToDevice, s->st));
    pg_compact<<<(unsigned)nc, nt, 0, s->st>>>(D, s->dFl, s->dMw, s->dOff, s->dIx, s->dTe, s->dMo);
    CK(cudaGetLastError());
    if(TIMON) CK(cudaEventRecord(s->t1, s->st));
    if(tot > 0){
        CUR->launch(s->st, tot, s->dK, s->dS, dEX, K_, H_, s->dF, s->dA, 2, st, s->dIx);
        CK(cudaGetLastError());
        if(TIMON) CK(cudaEventRecord(s->t2, s->st));
        CK(cudaMemcpyAsync(s->hF, s->dF, tot*sizeof(double), cudaMemcpyDeviceToHost, s->st));
        CK(cudaMemcpyAsync(s->hA, s->dA, tot*sizeof(double), cudaMemcpyDeviceToHost, s->st));
        CK(cudaMemcpyAsync(s->hIx, s->dIx, tot*sizeof(unsigned), cudaMemcpyDeviceToHost, s->st));
        CK(cudaMemcpyAsync(s->hTe, s->dTe, tot, cudaMemcpyDeviceToHost, s->st));
        CK(cudaMemcpyAsync(s->hMo, s->dMo, tot, cudaMemcpyDeviceToHost, s->st));
    }
    else if(TIMON) CK(cudaEventRecord(s->t2, s->st));
    CK(cudaEventRecord(s->ev, s->st));
}

void gpu_wait_pred(int slot, long *n, const double **fw, const double **abw, const unsigned **ix,
                   const unsigned char **te, const unsigned char **mw, long *nskip){
    slot_t *s = &SL[slot];
    if(s->pnc > 0){ CK(cudaEventSynchronize(s->ev));
        if(TIMON && s->tim){ float a, b; CK(cudaEventElapsedTime(&a, s->t0, s->t1)); CK(cudaEventElapsedTime(&b, s->t1, s->t2)); TSEL += a; TEVAL += b; } }
    *n = s->n; *fw = s->hF; *abw = s->hA; *ix = s->hIx; *te = s->hTe; *mw = s->hMo; *nskip = s->pnc > 0 ? (long)*s->hNsk : 0;
}

void gpu_pred_timing(double *sel, double *ev, double *sync){ *sel = TSEL*1e-3; *ev = TEVAL*1e-3; *sync = TSYNC; TSEL = TEVAL = TSYNC = 0; }
