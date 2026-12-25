// The largest eigenvalues and their vectors of a symmetric matrix. LAPACK's dsyevr computes only the ones asked for,
// which Armadillo does not offer. The file stands alone because R's LAPACK header and Armadillo's declarations clash.
#define USE_FC_LEN_T
#include <algorithm>
#include <vector>
#include <Rconfig.h>
#include <R_ext/Lapack.h>
#ifndef FCONE
#define FCONE
#endif

// A (n x n, overwritten); val: r values, largest first; vec: n x r. False when LAPACK fails.
bool top_eigen(double* A, int n, int r, double* val, double* vec) {
  if (n < 1 || r < 1 || r > n) {
    return false;
  }
  int il = n - r + 1, iu = n, m = 0, info = 0, lwork = std::max(26 * n, 1), liwork = std::max(10 * n, 1);
  double vl = 0, vu = 0, tol = 0;
  std::vector<double> e(n), Z((size_t)n * r), work(lwork);
  std::vector<int> support(2 * n), iwork(liwork);
  F77_CALL(dsyevr)("V", "I", "L", &n, A, &n, &vl, &vu, &il, &iu, &tol, &m, e.data(), Z.data(), &n, support.data(),
                   work.data(), &lwork, iwork.data(), &liwork, &info FCONE FCONE FCONE);
  if (info != 0 || m != r) {
    return false;
  }
  for (int j = 0; j < r; j++) {
    val[j] = e[r - 1 - j];
    std::copy(Z.begin() + (size_t)(r - 1 - j) * n, Z.begin() + (size_t)(r - j) * n, vec + (size_t)j * n);
  }
  return true;
}
