#include "fect.h"

// Fast fits of the binary (probit) model.

bool top_eigen(double* A, int n, int r, double* val, double* vec); // top_eigen.cpp

// log Phi(z) and phi(z)/Phi(z) in one pass; rational approximations of Cody (1969), the ones behind R's pnorm()
static inline void probit_cell(double z, double& logp, double& mills) {
  static const double a[5] = {2.2352520354606839287, 161.02823106855587881, 1067.6894854603709582, 18154.981253343561249, .065682337918207449113};
  static const double b[4] = {47.20258190468824187, 976.09855173777669322, 10260.932208618978205, 45507.789335026729956};
  static const double c[9] = {.39894151208813466764, 8.8831497943883759412, 93.506656132177855979, 597.27027639480026226, 2494.5375852903726711, 6848.1904505362823326, 11602.651437647350124, 9842.7148383839780218, 1.0765576773720192317e-8};
  static const double d[8] = {22.266688044328115691, 235.38790178262499861, 1519.377599407554805, 6485.558298266760755, 18615.571640885098091, 34900.952721145977266, 38912.003286093271411, 19685.429676859990727};
  static const double p[6] = {.21589853405795699, .1274011611602473639, .022235277870649807, .001421619193227893466, 2.9112874951168792e-5, .02307344176494017303};
  static const double q[5] = {1.28426009614491121, .468238212480865118, .0659881378689285515, .00378239633202758244, 7.29751555083966205e-5};
  const double k = 0.398942280401432677939946; // 1/sqrt(2 pi)
  double y = std::fabs(z), num, den;
  if (y <= 0.67448975) {
    double s = z * z; num = a[4] * s; den = s;
    for (int i = 0; i < 3; i++) { num = (num + a[i]) * s; den = (den + b[i]) * s; }
    double P = 0.5 + z * (num + a[3]) / (den + b[3]);
    logp = std::log(P); mills = k * std::exp(-0.5 * s) / P; return;
  }
  double t; // tail probability = exp(-y^2/2) * t
  if (y <= 5.656854249492380195) {
    num = c[8] * y; den = y;
    for (int i = 0; i < 7; i++) { num = (num + c[i]) * y; den = (den + d[i]) * y; }
    t = (num + c[7]) / (den + d[7]);
  } else {
    double s = 1.0 / (z * z); num = p[5] * s; den = s;
    for (int i = 0; i < 4; i++) { num = (num + p[i]) * s; den = (den + q[i]) * s; }
    t = (k - s * (num + p[4]) / (den + q[4])) / y;
  }
  if (z < 0) { logp = -0.5 * y * y + std::log(t); mills = k / t; }
  else { double e = std::exp(-0.5 * y * y); logp = std::log1p(-e * t); mills = k * e / (1.0 - e * t); }
}
// [[Rcpp::export]]
NumericMatrix probit_cells(NumericVector z) { NumericMatrix o(z.size(), 2); for (int i = 0; i < z.size(); i++) { double l, m; probit_cell(z[i], l, m); o(i,0) = l; o(i,1) = m; } return o; }


/* ---- rounds with factors (method = "ife", r > 0) ---- */

// One pass over the untreated cells at the index `fit`: the log-likelihood, the sum of the latent outcome's
// variances, and Ystar = fit + E[error | outcome]. Before, three functions went over the cells and called pnorm()
// and dnorm() up to seven times per cell.
static double probit_pass(const arma::mat& Y, const arma::mat& I, const arma::mat& fit, arma::mat& Ystar, double& vsum) {
  double ll = 0, l, m;
  vsum = 0;
  for (arma::uword c = 0; c < fit.n_elem; c++) {
    if (I[c] == 0) {
      Ystar[c] = fit[c];
      continue;
    }
    const bool one = Y[c] == 1;
    const double z = one ? fit[c] : -fit[c];
    probit_cell(z, l, m);
    ll += l;
    vsum += 1 - m * (z + m);
    Ystar[c] = fit[c] + (one ? m : -m);
  }
  return ll;
}

// Least squares of y on the columns of Z (n x k), both overwritten. False when Z is close to rank deficient.
static bool small_ls(double* Z, double* y, int n, int k, double* coef) {
  double R[64];
  if (n < k || k > 8) {
    return false;
  }
  for (int j = 0; j < k; j++) {
    double* zj = Z + (size_t)j * n;
    double before = 0, after = 0;
    for (int i = 0; i < n; i++) before += zj[i] * zj[i];
    for (int pass = 0; pass < 2; pass++) { // twice: orthogonal to rounding
      for (int h = 0; h < j; h++) {
        const double* zh = Z + (size_t)h * n;
        double s = 0;
        for (int i = 0; i < n; i++) s += zh[i] * zj[i];
        for (int i = 0; i < n; i++) zj[i] -= s * zh[i];
        R[h * 8 + j] = pass == 0 ? s : R[h * 8 + j] + s;
      }
    }
    for (int i = 0; i < n; i++) after += zj[i] * zj[i];
    if (!(after > 1e-16 * before) || !(before > 0)) {
      return false;
    }
    const double d = std::sqrt(after);
    R[j * 8 + j] = d;
    for (int i = 0; i < n; i++) zj[i] /= d;
    double s = 0;
    for (int i = 0; i < n; i++) s += zj[i] * y[i];
    for (int i = 0; i < n; i++) y[i] -= s * zj[i];
    coef[j] = s;
  }
  for (int j = k - 1; j >= 0; j--) {
    for (int h = j + 1; h < k; h++) coef[j] -= R[j * 8 + h] * coef[h];
    coef[j] /= R[j * 8 + j];
  }
  return true;
}

// Regressions of the columns of E (cells with I != 0) on `A`, with a constant where `intercept` is true.
// The first column is special in models with fixed effects: 0 = like the others, 1 = no constant, 2 = left at zero.
static void column_ls(const arma::mat& E, const arma::mat& I, const arma::mat& A, bool intercept, int first, arma::mat& B, arma::vec& mu) {
  const int n = E.n_rows, r = A.n_cols;
  std::vector<double> Z((size_t)n * (r + 1)), y(n);
  std::vector<double> coef(r + 1);
  std::vector<int> at(n);
  for (arma::uword i = 0; i < E.n_cols; i++) {
    B.row(i).zeros();
    mu[i] = 0;
    if (i == 0 && first == 2) {
      continue;
    }
    const bool c = intercept && !(i == 0 && first == 1);
    const int k = r + c;
    const double *e = E.colptr(i), *obs = I.colptr(i);
    int m = 0;
    for (int t = 0; t < n; t++) if (obs[t] == 1) at[m++] = t;
    auto fill = [&]() {
      for (int t = 0; t < m; t++) y[t] = e[at[t]];
      if (c) for (int t = 0; t < m; t++) Z[t] = 1;
      for (int j = 0; j < r; j++) {
        const double* a = A.colptr(j);
        double* z = &Z[(size_t)(j + c) * m];
        for (int t = 0; t < m; t++) z[t] = a[at[t]];
      }
    };
    fill();
    if (!small_ls(Z.data(), y.data(), m, k, coef.data())) {
      fill(); // the smallest solution, as before
      const arma::mat ZZ(Z.data(), m, k, false, true);
      const arma::vec yy(y.data(), m, false, true);
      const arma::vec b = arma::pinv(ZZ) * yy;
      for (int j = 0; j < k; j++) coef[j] = b[j];
    }
    if (c) mu[i] = coef[0];
    for (int j = 0; j < r; j++) B(i, j) = coef[j + c];
  }
}

// The covariates as columns, zero where the cell is not used in the fit, and the inverse of their cross product.
static void masked_covariates(const arma::cube& X, const arma::mat& I, bool constant, arma::mat& Z, arma::mat& inv) {
  const int p = X.n_slices + constant;
  arma::cube XX(I.n_rows, I.n_cols, p);
  if (constant) {
    XX.slice(0) = I;
  }
  for (int j = constant; j < p; j++) {
    XX.slice(j) = FE_adj(X.slice(j - constant), I);
  }
  inv = XXinv(XX);
  Z = arma::mat(XX.memptr(), I.n_elem, p);
}

/* The factor model for a binary outcome (probit): the rounds of inter_fe_d_ub(), QR = FALSE. Each round computes the
 * expected latent outcome, the coefficients, the fixed effects and factors, and the scale, and the rounds stop when
 * the mean log-likelihood changes by at most tol. */
// [[Rcpp::export]]
List probit_ife(const arma::mat& Y, const arma::mat& Y_fit0, const arma::mat& FE0, const arma::cube& X, const arma::mat& I,
                int r, int force, int mniter = 5000, double w = 1.0, double tol = 1e-5) {
  const int T = Y.n_rows, N = Y.n_cols, p = X.n_slices;
  const double obs = arma::accu(I);
  const bool wide = T < N;
  const int n = std::min(T, N);
  r = std::min(r, n);
  arma::mat Z, inv, beta(p, 1, arma::fill::zeros);
  if (p > 0) {
    masked_covariates(X, I, false, Z, inv);
  }
  arma::mat fit = Y_fit0, FE = FE0, Ystar(T, N), xb(T, N, arma::fill::zeros), E(T, N), S2, U, inner;
  arma::vec val, unit(N, arma::fill::zeros), period(T, arma::fill::zeros);
  double mean = 0, scale = 1, before = 0, now = 0, vsum = 0, dif = 1;
  int niter = 0;
  ConstantStart start;
  List last;
  const bool slow = force == 0 || r == 0; // these keep the general routine
  double ll = probit_pass(Y, I, fit, Ystar, vsum);
  while (dif > tol && niter < mniter) {
    niter++;
    if (niter % 1000 == 0) {
      Rcpp::checkUserInterrupt();
    }
    if (p > 0) {
      E = Ystar - FE;
      const arma::vec e(E.memptr(), E.n_elem, false, true);
      beta = inv * (Z.t() * e);
      arma::vec b(xb.memptr(), xb.n_elem, false, true);
      b = Z * beta;
    }
    for (arma::uword c = 0; c < E.n_elem; c++) {
      E[c] = I[c] == 0 ? FE[c] : Ystar[c] - xb[c];
    }
    if (slow) {
      last = ife_from(E, force, 0, r, 0, 0, start);
      FE = as<arma::mat>(last["FE"]);
    } else {
      mean = arma::accu(E) / E.n_elem;
      if (force == 1 || force == 3) unit = arma::mean(E, 0).t();
      if (force == 2 || force == 3) period = arma::mean(E, 1);
      const double back = force == 3 ? mean : 0;
      for (int i = 0; i < N; i++) {
        const double a = unit[i] - back;
        for (int t = 0; t < T; t++) {
          FE(t, i) = a + period[t];
        }
      }
      E -= FE;
      S2 = wide ? arma::mat(E * E.t()) : arma::mat(E.t() * E);
      S2 /= (double)N * T;
      U.set_size(n, r);
      val.set_size(r);
      if (!S2.is_finite() || !top_eigen(S2.memptr(), n, r, val.memptr(), U.memptr())) {
        arma::mat V;
        arma::vec s;
        S2 = wide ? arma::mat(E * E.t()) : arma::mat(E.t() * E);
        svd_checked(U, s, V, S2 / ((double)N * T));
        U = U.head_cols(r);
        val = s.head(r);
      }
      if (wide) {
        inner = E.t() * U;
        FE += U * inner.t();
      } else {
        inner = E * U;
        FE += inner * U.t();
      }
    }
    double rss = 0;
    for (arma::uword c = 0; c < E.n_elem; c++) {
      fit[c] = xb[c] + FE[c];
      if (I[c] == 1) {
        const double e = Ystar[c] - fit[c];
        rss += e * e;
      }
    }
    scale = std::sqrt(S(1.0, obs / (rss + vsum), w));
    fit *= scale;
    FE *= scale;
    ll = probit_pass(Y, I, fit, Ystar, vsum);
    now = ll / obs;
    dif = std::abs(now - before);
    before = now;
  }
  List out;
  out["niter"] = niter;
  out["loglikelihood"] = now;
  beta *= scale;
  if (p > 0) {
    fit = FE;
    for (int j = 0; j < p; j++) {
      fit += X.slice(j) * beta(j);
    }
    out["beta"] = beta;
  }
  out["fit"] = fit;
  out["validX"] = p > 0 ? 1 : 0;
  out["IC"] = (r * (N + T) - std::pow((double)r, 2) + p) * std::log(obs) / obs - 2 * ll / obs;
  if (slow) {
    out["mu"] = as<double>(last["mu"]) * scale;
    if (r > 0) {
      out["factor"] = as<arma::mat>(last["factor"]);
      out["lambda"] = arma::mat(as<arma::mat>(last["lambda"]) * scale);
      out["VNT"] = arma::mat(as<arma::mat>(last["VNT"]) * scale);
    }
    if (force == 1 || force == 3) out["alpha"] = arma::mat(as<arma::mat>(last["alpha"]) * scale);
    if (force == 2 || force == 3) out["xi"] = arma::mat(as<arma::mat>(last["xi"]) * scale);
    return out;
  }
  out["mu"] = mean * scale;
  arma::mat F, L;
  if (wide) {
    F = U * std::sqrt((double)T);
    L = inner / std::sqrt((double)T);
  } else {
    L = U * std::sqrt((double)N);
    F = inner / std::sqrt((double)N);
  }
  out["factor"] = F;
  out["lambda"] = arma::mat(L * scale);
  out["VNT"] = arma::mat(arma::diagmat(val) * scale);
  if (force == 1 || force == 3) out["alpha"] = arma::mat((unit - mean) * scale);
  if (force == 2 || force == 3) out["xi"] = arma::mat((period - mean) * scale);
  return out;
}

/* The same model with QR = TRUE: the rounds of inter_fe_d_qr_ub(). The factors and loadings come from regressions by
 * unit and by period, with the first unit's and the first period's effects set to zero. */
// [[Rcpp::export]]
List probit_ife_qr(const arma::mat& Y, const arma::mat& Y_fit0, const arma::mat& FE0, const arma::mat& factor0, const arma::mat& xi0,
                   const arma::cube& X, const arma::mat& I, int r, int force, int mniter = 5000, double w = 1.0, double tol = 1e-5) {
  const int T = Y.n_rows, N = Y.n_cols, p = X.n_slices + 1;
  const double obs = arma::accu(I);
  const bool units = force == 1 || force == 3, periods = force == 2 || force == 3;
  arma::mat Z, inv, beta(p, 1, arma::fill::zeros);
  masked_covariates(X, I, true, Z, inv);
  const arma::mat It = I.t();
  arma::mat fit = Y_fit0, FE = FE0, F = factor0, L(N, r, arma::fill::zeros), lambda, Ystar(T, N), xb(T, N), E(T, N), EE, Et;
  arma::vec xi = arma::vectorise(xi0), alpha(N, arma::fill::zeros);
  double scale = 1, before = 0, now = 0, vsum = 0, dif = 1;
  int niter = 0;
  double ll = probit_pass(Y, I, fit, Ystar, vsum);
  while (dif > tol && niter < mniter) {
    niter++;
    if (niter % 1000 == 0) {
      Rcpp::checkUserInterrupt();
    }
    {
      E = Ystar - FE;
      const arma::vec e(E.memptr(), E.n_elem, false, true);
      beta = inv * (Z.t() * e);
      arma::vec b(xb.memptr(), xb.n_elem, false, true);
      b = Z * beta;
    }
    E = Ystar - xb;
    EE = E;
    if (periods) EE.each_col() -= xi;
    column_ls(EE, I, F, units, force == 1 ? 1 : (force >= 2 ? 2 : 0), L, alpha);
    EE = E;
    if (units) EE.each_row() -= alpha.t();
    Et = EE.t();
    column_ls(Et, It, L, periods, force == 2 ? 1 : (force == 1 || force == 3 ? 2 : 0), F, xi);
    FE = F * L.t();
    if (units) FE.each_row() += alpha.t();
    if (periods) FE.each_col() += xi;
    { // the normalization of qr_factor()
      arma::mat Q1, R1, Q2, R2;
      arma::qr_econ(Q1, R1, F);
      arma::qr(Q2, R2, arma::mat(R1 * L.t()));
      F = std::sqrt((double)T) * Q1 * Q2;
      lambda = R2.t() / std::sqrt((double)T);
    }
    double rss = 0;
    for (arma::uword c = 0; c < E.n_elem; c++) {
      fit[c] = xb[c] + FE[c];
      if (I[c] == 1) {
        const double e = Ystar[c] - fit[c];
        rss += e * e;
      }
    }
    scale = std::sqrt(S(1.0, obs / (rss + vsum), w));
    fit *= scale;
    FE *= scale;
    if (periods) xi *= scale;
    ll = probit_pass(Y, I, fit, Ystar, vsum);
    now = ll / obs;
    dif = std::abs(now - before);
    before = now;
  }
  List out;
  out["niter"] = niter;
  out["loglikelihood"] = now;
  beta *= scale;
  fit = FE + beta(0);
  for (int j = 1; j < p; j++) {
    fit += X.slice(j - 1) * beta(j);
  }
  out["mu"] = (double)beta(0);
  if (p > 1) {
    out["beta"] = arma::mat(beta.rows(1, p - 1));
  }
  out["fit"] = fit;
  out["validX"] = 1;
  out["IC"] = (r * (N + T) - std::pow((double)r, 2) + p) * std::log(obs) / obs - 2 * ll / obs;
  out["factor"] = F;
  out["lambda"] = arma::mat(lambda * scale);
  if (units) out["alpha"] = arma::mat(alpha * scale);
  if (periods) out["xi"] = arma::mat(xi); // already on the final scale
  return out;
}

/* ---- no factors: the maximum of the likelihood by Newton steps ---- */

// Least squares on unit and period effects over the used cells (I != 0). take_out() replaces x by x minus the fitted
// effects, in every cell. The effects of the shorter side are solved for directly.
class Effects {
  const arma::mat& I;
  const int T, N;
  const bool unit, period, byunit; // byunit: the units are the shorter side
  arma::vec nu, np;
  arma::mat R, P;
  bool direct, chol_ok;

public:
  Effects(const arma::mat& I_, bool unit_, bool period_)
      : I(I_), T(I_.n_rows), N(I_.n_cols), unit(unit_), period(period_), byunit(I_.n_cols < I_.n_rows), direct(false), chol_ok(false) {
    nu = arma::sum(I, 0).t();
    np = arma::sum(I, 1);
    if (!unit || !period || std::min(T, N) > 600) {
      return;
    }
    const arma::vec& own = byunit ? nu : np;
    arma::vec other = byunit ? np : nu;
    for (double& v : other) v = v > 0 ? 1 / std::sqrt(v) : 0;
    const arma::mat A = byunit ? arma::mat(I.each_col() % other) : arma::mat((I.each_row() % other.t()).t());
    arma::mat S = arma::diagmat(own) - A.t() * A;
    const double lift = arma::mean(own) / own.n_elem;
    S += lift; // the effects are defined up to a constant
    direct = true;
    chol_ok = arma::chol(R, S) && R.diag().min() > 1e-6 * R.diag().max();
    if (!chol_ok) P = arma::pinv(S, 1e-10); // not connected, or a period or unit without a used cell
  }

  void sums(const arma::vec& x, arma::vec& u, arma::vec& t) const {
    u.zeros(N);
    t.zeros(T);
    for (int i = 0; i < N; i++) {
      const double *q = x.memptr() + (arma::uword)i * T, *w = I.colptr(i);
      for (int k = 0; k < T; k++) if (w[k] != 0) { u[i] += q[k]; t[k] += q[k]; }
    }
  }

  void subtract(arma::vec& x, const arma::vec& a, const arma::vec& b) const {
    for (int i = 0; i < N; i++) {
      double* q = x.memptr() + (arma::uword)i * T;
      for (int k = 0; k < T; k++) q[k] -= a[i] + b[k];
    }
  }

  void take_out(arma::vec& x) const {
    if (!unit && !period) return;
    arma::vec u, t, a(N, arma::fill::zeros), b(T, arma::fill::zeros);
    auto means = [](const arma::vec& s, const arma::vec& n, arma::vec& m) { for (arma::uword k = 0; k < s.n_elem; k++) m[k] = n[k] > 0 ? s[k] / n[k] : 0; };
    double before = 0;
    for (int round = 0; round < (direct ? 2 : 2000); round++) { // the second direct round removes rounding error
      sums(x, u, t);
      if (!(unit && period)) {
        if (unit) means(u, nu, a); else means(t, np, b);
        subtract(x, a, b);
        return;
      }
      if (direct) {
        arma::vec m(byunit ? T : N), rhs;
        means(byunit ? t : u, byunit ? np : nu, m);
        rhs = byunit ? arma::vec(u - I.t() * m) : arma::vec(t - I * m);
        const arma::vec sol = chol_ok ? arma::vec(arma::solve(arma::trimatu(R), arma::solve(arma::trimatl(R.t()), rhs))) : arma::vec(P * rhs);
        if (byunit) { a = sol; means(t - I * a, np, b); } else { b = sol; means(u - I.t() * b, nu, a); }
        subtract(x, a, b);
      } else {
        means(u, nu, a);
        means(t - I * a, np, b);
        subtract(x, a, b);
        const double moved = arma::dot(nu, a % a) + arma::dot(np, b % b);
        if (round == 0) before = moved;
        if (moved <= 1e-24 * before) return;
      }
    }
  }
};

// Which covariates have something left after the effects, and that part on one scale (size 0: nothing left).
static void within_covariates(const arma::cube& X, const arma::mat& I, const Effects& effects, arma::mat& Z, arma::vec& size) {
  const arma::uword M = I.n_elem;
  const double obs = arma::accu(I);
  Z.set_size(M, X.n_slices);
  size.zeros(X.n_slices);
  for (arma::uword j = 0; j < X.n_slices; j++) {
    arma::vec x = arma::vectorise(X.slice(j));
    double m = 0, before = 0, after = 0;
    for (arma::uword c = 0; c < M; c++) if (I[c] != 0) m += x[c];
    x -= m / obs;
    for (arma::uword c = 0; c < M; c++) if (I[c] != 0) before += x[c] * x[c];
    effects.take_out(x);
    for (arma::uword c = 0; c < M; c++) if (I[c] != 0) after += x[c] * x[c];
    size[j] = after > 1e-16 * before && after > 0 ? std::sqrt(after / obs) : 0;
    if (size[j] > 0) Z.col(j) = x / size[j]; else Z.col(j).zeros();
  }
}

/* Starting values of a probit fit: least squares of the outcome on the covariates and the effects over the used cells.
 * Returns the fitted values of every cell, and the constant, unit and period effects. */
// [[Rcpp::export]]
List additive_ls(const arma::mat& Y, const arma::cube& X, const arma::mat& I, bool unit, bool period) {
  const int T = Y.n_rows, N = Y.n_cols, p = X.n_slices;
  const double obs = arma::accu(I);
  const Effects effects(I, unit, period);
  arma::mat Z;
  arma::vec size, b(p, arma::fill::zeros), y = arma::vectorise(Y % I);
  within_covariates(X, I, effects, Z, size);
  arma::vec r = y;
  const double m = arma::accu(y) / obs;
  r -= m;
  effects.take_out(r);
  if (p > 0) {
    const arma::vec w = arma::vectorise(I);
    const arma::mat C = Z.t() * (Z.each_col() % w);
    const arma::vec c = Z.t() * (r % w);
    b = arma::pinv(C, 1e-12) * c;
    r -= Z * b;
    for (int j = 0; j < p; j++) b[j] = size[j] > 0 ? b[j] / size[j] : 0;
  }
  // y - r is effects + X b on every cell; what is left after X b is the additive part
  const arma::mat fit = arma::reshape(y - r, T, N);
  arma::mat A = fit;
  for (int j = 0; j < p; j++) A -= X.slice(j) * b[j];
  const double mu = arma::accu(A) / A.n_elem;
  return List::create(_["fit"] = fit, _["mu"] = mu, _["alpha"] = arma::mat(arma::mean(A, 0).t() - mu), _["xi"] = arma::mat(arma::mean(A, 1) - mu));
}

/* index = constant + unit effects + period effects + X b. The likelihood is concave, so the steps lead to its maximum
 * from any start. They stop when neither the mean log-likelihood nor a predicted probability in a cell of `target`
 * changes by more than tol in three steps in a row. A unit whose outcomes are all 0 or all 1 has no finite effect: its
 * predicted probabilities go to 0 or 1. */
// [[Rcpp::export]]
List probit_additive(const arma::mat& Y, const arma::cube& X, const arma::mat& I, const arma::mat& target,
                     int force, bool first_zero, int mniter = 1000, double tol = 1e-8) {
  const int T = Y.n_rows, N = Y.n_cols, p = X.n_slices;
  const bool unit = force == 1 || force == 3, period = force == 2 || force == 3, constant = force == 0;
  const arma::uword M = Y.n_elem;
  const double obs = arma::accu(I);
  // covariates without their unit and period means and on one scale: the steps then do not depend on units of measurement
  arma::mat Z;
  arma::vec size;
  within_covariates(X, I, Effects(I, unit, period), Z, size);
  arma::vec b(p, arma::fill::zeros), G(M), W(M);
  double ll = 0;
  arma::vec E(M, arma::fill::zeros), dE(M), prob(M, arma::fill::zeros);
  { // start: the constant that fits the share of ones
    double ones = 0;
    for (arma::uword c = 0; c < M; c++) if (I[c] != 0) ones += Y[c];
    const double c0 = R::qnorm(std::min(std::max(ones / obs, 1e-3), 1 - 1e-3), 0, 1, 1, 0);
    E.fill(c0);
  }
  auto derivs = [&]() {
    double s = 0, l, m;
    for (arma::uword c = 0; c < M; c++) {
      if (I[c] == 0) { G[c] = W[c] = 0; continue; }
      const bool one = Y[c] == 1;
      const double z = one ? E[c] : -E[c];
      probit_cell(z, l, m);
      s += l;
      G[c] = one ? m : -m;
      W[c] = std::max(m * (m + z), 0.0);
    }
    return s;
  };
  auto loglik = [&](const arma::vec& e, double step) {
    double s = 0, l, m;
    for (arma::uword c = 0; c < M; c++) if (I[c] != 0) {
      const double z = e[c] + step * dE[c];
      probit_cell(Y[c] == 1 ? z : -z, l, m);
      s += l;
    }
    return s;
  };
  struct Part { arma::vec a, x, b; double mu; };
  auto up = [&](const arma::vec& g, Part& o) { // sums over the cells of each effect
    o.a.zeros(N); o.x.zeros(T); o.mu = 0;
    for (int i = 0; i < N; i++) {
      const double* q = g.memptr() + (arma::uword)i * T;
      double s = 0;
      for (int t = 0; t < T; t++) { s += q[t]; o.x[t] += q[t]; }
      o.a[i] = s;
      o.mu += s;
    }
    if (!unit) o.a.zeros();
    if (!period) o.x.zeros();
    if (!constant) o.mu = 0;
    o.b = Z.t() * g;
  };
  auto down = [&](const Part& v, arma::vec& e) { // the change of the index
    if (p > 0) e = Z * v.b; else e.zeros(M);
    for (int i = 0; i < N; i++) {
      double* q = e.memptr() + (arma::uword)i * T;
      const double s = v.a[i] + v.mu;
      for (int t = 0; t < T; t++) q[t] += s + v.x[t];
    }
  };
  auto dot = [](const Part& u, const Part& v) { return arma::dot(u.a, v.a) + arma::dot(u.x, v.x) + arma::dot(u.b, v.b) + u.mu * v.mu; };
  ll = derivs();
  for (arma::uword c = 0; c < M; c++) if (target[c] != 0) prob[c] = R::pnorm(E[c], 0, 1, 1, 0);
  Part g, h, s, r, z, d, Hd;
  arma::vec Q(M);
  arma::mat inv;
  int niter = 0, quiet = 0;
  bool converged = false;
  while (niter < mniter && !converged) {
    niter++;
    up(G, g);
    up(W, h);
    if (p > 0) {
      arma::mat C = Z.t() * (Z.each_col() % W);
      C.diag() += 1e-12 * (1 + arma::trace(C));
      if (!arma::inv_sympd(inv, C)) inv = arma::pinv(C);
    }
    auto prec = [&](const Part& u, Part& o) {
      o = u;
      for (int i = 0; i < N; i++) o.a[i] = h.a[i] > 0 ? u.a[i] / h.a[i] : 0;
      for (int t = 0; t < T; t++) o.x[t] = h.x[t] > 0 ? u.x[t] / h.x[t] : 0;
      if (constant) o.mu = h.mu > 0 ? u.mu / h.mu : 0;
      if (p > 0) o.b = inv * u.b;
    };
    // conjugate gradients for the Newton equations
    s.a.zeros(N); s.x.zeros(T); s.b.zeros(p); s.mu = 0;
    r = g;
    prec(r, z);
    d = z;
    double rz = dot(r, z);
    const double rz0 = rz, enough = rz0 * std::min(1e-4, rz0 / obs);
    if (!(rz0 > 1e-26 * obs)) { converged = true; break; }
    for (int k = 0; k < 500; k++) {
      down(d, dE);
      Q = W % dE;
      up(Q, Hd);
      const double curve = dot(d, Hd);
      if (!(curve > 0)) break;
      const double step = rz / curve;
      s.a += step * d.a; s.x += step * d.x; s.b += step * d.b; s.mu += step * d.mu;
      r.a -= step * Hd.a; r.x -= step * Hd.x; r.b -= step * Hd.b; r.mu -= step * Hd.mu;
      prec(r, z);
      const double next = dot(r, z);
      if (!(next > enough)) break;
      const double beta = next / rz;
      rz = next;
      d.a = z.a + beta * d.a; d.x = z.x + beta * d.x; d.b = z.b + beta * d.b; d.mu = z.mu + beta * d.mu;
    }
    down(s, dE);
    double step = 1, now = loglik(E, 1);
    int halvings = 0;
    while (!(now >= ll) && halvings < 40) { step *= 0.5; halvings++; now = loglik(E, step); }
    if (!(now >= ll)) { converged = true; break; } // no further increase within rounding
    b += step * s.b;
    E += step * dE;
    const double gain = now - ll;
    ll = derivs();
    double moved = 0;
    for (arma::uword c = 0; c < M; c++) if (target[c] != 0) {
      const double q = R::pnorm(E[c], 0, 1, 1, 0);
      moved = std::max(moved, std::abs(q - prob[c]));
      prob[c] = q;
    }
    quiet = gain / obs <= tol && moved <= tol ? quiet + 1 : 0;
    converged = quiet >= 3;
  }
  // back to the covariates as given
  arma::mat beta(p, 1, arma::fill::zeros), fit = arma::reshape(E, T, N), FE = fit;
  for (int j = 0; j < p; j++) if (size[j] > 0) {
    beta(j, 0) = b[j] / size[j];
    FE -= X.slice(j) * beta(j, 0);
  }
  List out;
  out["niter"] = niter;
  out["converged"] = converged;
  out["loglikelihood"] = ll / obs;
  if (p > 0) out["beta"] = beta;
  out["fit"] = fit;
  out["validX"] = p > 0 || first_zero ? 1 : 0;
  out["IC"] = (p + first_zero) * std::log(obs) / obs - 2 * ll / obs;
  if (first_zero) { // QR = TRUE: the first unit's and the first period's effects are zero
    const double m = FE(0, 0);
    out["mu"] = m;
    if (unit) out["alpha"] = arma::mat(FE.row(0).t() - m);
    if (period) out["xi"] = arma::mat(FE.col(0) - m);
  } else {
    const double m = arma::accu(FE) / FE.n_elem;
    out["mu"] = m;
    if (unit) out["alpha"] = arma::mat(arma::mean(FE, 0).t() - m);
    if (period) out["xi"] = arma::mat(arma::mean(FE, 1) - m);
  }
  return out;
}
