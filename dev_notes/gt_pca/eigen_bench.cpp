// The internal engine of grm_rank_update() (Eigen float products over panels
// of 256 columns, OpenMP over panels), on one sub-block of 1,024 loci.
// Built twice: baseline x86-64 (SSE2, as CRAN builds) and -mavx2 -mfma.
#define EIGEN_DONT_PARALLELIZE
#include <Eigen/Core>
#include <cstdio>
#include <cstdlib>
#include <chrono>
#include <omp.h>
int main(int argc, char** argv) {
  if (argc != 4) {
    fprintf(stderr, "usage: %s <individuals> <threads> <repeats>\n", argv[0]);
    return 1;
  }
  const Eigen::Index n = atoi(argv[1]), ns = 1024;
  const int threads = atoi(argv[2]), reps = atoi(argv[3]);
  Eigen::MatrixXf zf = Eigen::MatrixXf::Random(n, ns);
  Eigen::MatrixXd g = Eigen::MatrixXd::Zero(n, n);
  const Eigen::Index panel = 256, n_panels = (n + panel - 1) / panel;
  double flops = (double)n * (n + 1) * ns;
  for (int r = 0; r <= reps; r++) {
    auto t0 = std::chrono::steady_clock::now();
    #pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
    for (Eigen::Index p = 0; p < n_panels; p++) {
      Eigen::Index j0 = p * panel, w = std::min(panel, n - j0);
      Eigen::MatrixXf prod = zf.middleRows(j0, n - j0) * zf.middleRows(j0, w).transpose();
      g.block(j0, j0, n - j0, w) += prod.cast<double>();
    }
    double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (r > 0) printf("n=%ld threads=%d %.3f s %.0f GFLOPS (lower triangle + panel squares)\n",
                      (long)n, threads, s, flops / s / 1e9);
  }
  return g(n - 1, 0) > 1e30;
}
