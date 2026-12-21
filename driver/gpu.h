/* gpu.h -- the CUDA back end (make GPU=1): the double half of eval_batch on the GPU. */
#pragma once
#ifdef __cplusplus
extern "C" {
#endif
#ifdef __CUDACC__
typedef cudaStream_t sq_stream_t;
#else
typedef void *sq_stream_t;
#endif
/* launcher of one graph's batch kernel (gpu_kernel.h), on the device buffers */
typedef void (*sq_gpu_launch_t)(sq_stream_t st, long n, const short *k, const unsigned char *skip,
                                const double *EX, int K, double H, double *of, double *oab, int cmode, int cst,
                                const unsigned *ix);
typedef struct { const char *name; int D; sq_gpu_launch_t launch; } sq_gpu_t;

/* gpu.cu */
int  gpu_setup(const char *name, int D, const double *EX, int K, double H);   /* 1 if this graph has a GPU kernel */
void gpu_submit(int slot, long n, const int *k, int stride, const unsigned char *skip);
void gpu_wait(int slot, const double **fw, const double **abw);
/* the children of nc cells (cells[c*stride + d], skip per cell) at step st: nc << D results, in prep() order */
void gpu_submit_cells(int slot, long nc, const int *cells, int stride, const unsigned char *skip, int st);
const char *gpu_info(void);
/* The predictor on the GPU (last level, SINCQED_PREDICT): the 2h-value hash (sum.c's vslot_t table, vcap slots)
 * and the symmetry group (ng elements of nd ints each, element 0 the identity) go to the device once per level;
 * then per block of cells the GPU makes the children, applies the in-box, symmetry and prediction tests of
 * prep_cell(), compacts the kept ones in prep()'s order and evaluates them.  gpu_wait_pred returns their number,
 * f w, sum|terms| w, index (cell << D | b), shadow tier and orbit size, and the number the prediction skipped. */
int  gpu_pred_upload(const void *vs, long vcap, int ng, const int *syg, int nd);   /* 0: no room on the device */
void gpu_submit_pred(int slot, long nc, const int *cells, int stride, const unsigned char *skip, const unsigned char *tp,
                     int st, double thr, double pred, int esok);
void gpu_wait_pred(int slot, long *n, const double **fw, const double **abw, const unsigned **ix,
                   const unsigned char **te, const unsigned char **mw, long *nskip);
void gpu_pred_timing(double *sel, double *ev, double *sync);   /* SINCQED_TIMING: device s in selection / evaluation, host s waiting; resets */
#ifdef __cplusplus
}
#endif
