// Ways to add single-precision ssyrk/sgemm products of blocks of 1,024 loci
// into the double-precision GRM (lower triangle), at the AADR's size.
//  REF: dsyrk into G directly (the current "blas" engine)
//  A:   ssyrk (beta = 0) into a whole n x n float matrix, then a parallel add
//  B:   panels of 2,048 columns: ssyrk on the diagonal block, sgemm below,
//       into an (n - j0) x 2,048 float panel, then a parallel add
//  D:   our own OpenMP threads over panels of 256 columns (dynamic), each
//       calling a single-threaded sgemm into its own buffer and adding it
// GFLOPS count the useful products, n (n + 1) / 2 x K multiply-adds x 2.
#define _GNU_SOURCE
#include <dlfcn.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
void dsyrk_(const char*, const char*, const int*, const int*, const double*,
            const double*, const int*, const double*, double*, const int*);
void ssyrk_(const char*, const char*, const int*, const int*, const float*,
            const float*, const int*, const float*, float*, const int*);
void sgemm_(const char*, const char*, const int*, const int*, const int*,
            const float*, const float*, const int*, const float*, const int*,
            const float*, float*, const int*);
static void (*set_threads)(int);
static double now(void) {
  struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec + 1e-9 * t.tv_nsec;
}
int main(int argc, char** argv) {
  if (argc != 5) {
    fprintf(stderr, "usage: %s <individuals> <blocks> <threads> REF|A|B|D|E\n"
            "(E: tiles of $TR rows, default 256)\n", argv[0]);
    return 1;
  }
  const int n = atoi(argv[1]), nblocks = atoi(argv[2]), T = atoi(argv[3]);
  const char* which = argv[4];
  const int K = 1024;
  set_threads = (void (*)(int))dlsym(RTLD_DEFAULT, "openblas_set_num_threads");
  size_t nn = (size_t)n * n, nk = (size_t)n * K;
  float* Zf = malloc(nk * sizeof(float)); double* Zd = malloc(nk * sizeof(double));
  srand(1);
  for (size_t i = 0; i < nk; i++) { Zd[i] = (rand() % 3 - 1) * 0.7; Zf[i] = (float)Zd[i]; }
  double* G = calloc(nn, sizeof(double));
  const float onef = 1.0f, zerof = 0.0f; const double one = 1.0;
  omp_set_num_threads(T);
  double t0 = now();
  if (!strcmp(which, "REF")) {
    set_threads(T);
    for (int b = 0; b < nblocks; b++) dsyrk_("L", "N", &n, &K, &one, Zd, &n, &one, G, &n);
  } else if (!strcmp(which, "A")) {
    set_threads(T);
    float* C = malloc(nn * sizeof(float));
    for (int b = 0; b < nblocks; b++) {
      ssyrk_("L", "N", &n, &K, &onef, Zf, &n, &zerof, C, &n);
      #pragma omp parallel for schedule(dynamic, 16)
      for (int j = 0; j < n; j++)
        for (size_t i = j; i < (size_t)n; i++) G[i + (size_t)j * n] += C[i + (size_t)j * n];
    }
  } else if (!strcmp(which, "B")) {
    set_threads(T);
    const int W = 2048;
    float* P = malloc((size_t)n * W * sizeof(float));
    for (int b = 0; b < nblocks; b++) {
      for (int j0 = 0; j0 < n; j0 += W) {
        int w = (n - j0 < W) ? n - j0 : W, M = n - j0, Mb = M - w;
        ssyrk_("L", "N", &w, &K, &onef, Zf + j0, &n, &zerof, P, &M);
        if (Mb > 0) sgemm_("N", "T", &Mb, &w, &K, &onef, Zf + j0 + w, &n, Zf + j0, &n, &zerof, P + w, &M);
        #pragma omp parallel for schedule(dynamic, 16)
        for (int c = 0; c < w; c++)
          for (int r = c; r < M; r++) G[(size_t)(j0 + r) + (size_t)(j0 + c) * n] += P[r + (size_t)c * M];
      }
    }
  } else if (!strcmp(which, "D")) {
    set_threads(1);
    const int W = 256, np = (n + W - 1) / W;
    float** bufs = malloc(T * sizeof(float*));
    for (int t = 0; t < T; t++) bufs[t] = malloc((size_t)n * W * sizeof(float));
    for (int b = 0; b < nblocks; b++) {
      #pragma omp parallel for schedule(dynamic, 1)
      for (int p = 0; p < np; p++) {
        float* P = bufs[omp_get_thread_num()];
        int j0 = p * W, w = (n - j0 < W) ? n - j0 : W, M = n - j0;
        sgemm_("N", "T", &M, &w, &K, &onef, Zf + j0, &n, Zf + j0, &n, &zerof, P, &M);
        for (int c = 0; c < w; c++)
          for (int r = c; r < M; r++) G[(size_t)(j0 + r) + (size_t)(j0 + c) * n] += P[r + (size_t)c * M];
      }
    }
  } else if (!strcmp(which, "E")) {
    // square tiles of 256 rows x 256 columns of the lower triangle (row
    // blocks of each panel), shared dynamically, single-threaded sgemm each
    set_threads(1);
    const int W = 256, TR = getenv("TR") ? atoi(getenv("TR")) : 256;
    int nt = 0;
    for (int j0 = 0; j0 < n; j0 += W) nt += (n - j0 + TR - 1) / TR;
    int* tj = malloc(nt * sizeof(int)); int* tr = malloc(nt * sizeof(int));
    nt = 0;
    for (int j0 = 0; j0 < n; j0 += W)
      for (int r0 = j0; r0 < n; r0 += TR) { tj[nt] = j0; tr[nt] = r0; nt++; }
    float** bufs = malloc(T * sizeof(float*));
    for (int t = 0; t < T; t++) bufs[t] = malloc((size_t)TR * W * sizeof(float));
    for (int b = 0; b < nblocks; b++) {
      #pragma omp parallel for schedule(dynamic, 1)
      for (int t = 0; t < nt; t++) {
        float* P = bufs[omp_get_thread_num()];
        int j0 = tj[t], r0 = tr[t];
        int w = (n - j0 < W) ? n - j0 : W, M = (n - r0 < TR) ? n - r0 : TR;
        sgemm_("N", "T", &M, &w, &K, &onef, Zf + r0, &n, Zf + j0, &n, &zerof, P, &M);
        for (int c = 0; c < w; c++)
          for (int r = 0; r < M; r++) G[(size_t)(r0 + r) + (size_t)(j0 + c) * n] += P[r + (size_t)c * M];
      }
    }
  }
  double s = now() - t0;
  double flops = (double)n * (n + 1) * K * nblocks;
  // a checksum of the lower triangle (bits compared between variants)
  double sum = 0, wsum = 0;
  for (int j = 0; j < n; j++)
    for (int i = j; i < n; i++) { sum += G[i + (size_t)j * n]; wsum += G[i + (size_t)j * n] * (1 + (i * 7 + j * 13) % 101); }
  printf("%-3s n=%d threads=%d blocks=%d: %.3f s, %.0f GFLOPS, sum %.17g %.17g\n", which, n, T,
         nblocks, s, flops / s / 1e9, sum, wsum);
  return 0;
}
