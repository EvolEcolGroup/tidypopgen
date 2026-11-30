// OpenBLAS dsyrk vs ssyrk on the GRM's shape: C (n x n, lower) += A A^T,
// A n x k column-major (k loci of a block). Prints seconds and GFLOPS.
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
void dsyrk_(const char*, const char*, const int*, const int*, const double*,
            const double*, const int*, const double*, double*, const int*);
void ssyrk_(const char*, const char*, const int*, const int*, const float*,
            const float*, const int*, const float*, float*, const int*);
static double now(void) {
  struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec + 1e-9 * t.tv_nsec;
}
int main(int argc, char** argv) {
  if (argc != 4) {
    fprintf(stderr, "usage: %s <individuals> <loci per block> <repeats>\n", argv[0]);
    return 1;
  }
  int n = atoi(argv[1]), k = atoi(argv[2]), reps = atoi(argv[3]);
  size_t nk = (size_t)n * k, nn = (size_t)n * n;
  double* A = malloc(sizeof(double) * nk); double* C = calloc(nn, sizeof(double));
  float* Af = malloc(sizeof(float) * nk); float* Cf = calloc(nn, sizeof(float));
  srand(1);
  for (size_t i = 0; i < nk; i++) { A[i] = (rand() % 3 - 1) * 0.7; Af[i] = (float)A[i]; }
  double one = 1.0; float onef = 1.0f;
  dsyrk_("L", "N", &n, &k, &one, A, &n, &one, C, &n);
  ssyrk_("L", "N", &n, &k, &onef, Af, &n, &onef, Cf, &n);
  double flops = (double)n * (n + 1) * k;
  for (int r = 0; r < reps; r++) {
    double t0 = now();
    dsyrk_("L", "N", &n, &k, &one, A, &n, &one, C, &n);
    double t1 = now();
    ssyrk_("L", "N", &n, &k, &onef, Af, &n, &onef, Cf, &n);
    double t2 = now();
    printf("n=%d k=%d dsyrk %.3f s %.0f GFLOPS | ssyrk %.3f s %.0f GFLOPS\n", n, k,
           t1 - t0, flops / (t1 - t0) / 1e9, t2 - t1, flops / (t2 - t1) / 1e9);
  }
  return 0;
}
