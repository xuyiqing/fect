#include "fect.h"
#include <algorithm>

// functions for fixed effects
//
// Y_demean(), fe_add(), panel_factor() and ife_from() run in every round of the EM loops. They fill their
// lists with push_back(): in Rcpp, result["name"] = x throws and catches an exception when the name
// is new, and on macOS this took more time than the algebra.

/* unbalanced panel: response demean function */
// [[Rcpp::export]]
List Y_demean(const arma::mat& Y, int force) {
  int T = Y.n_rows;
  int N = Y.n_cols;
  double mu_Y = 0;
  arma::mat alpha_Y(N, 1, arma::fill::zeros);
  arma::mat xi_Y(T, 1, arma::fill::zeros);
  arma::mat YY = Y;
  mu_Y = accu(YY) / (N * T);
  if (force == 0) {
    YY = YY - mu_Y;
  }
  /* unit fixed effects */
  if (force == 1) {
    alpha_Y = mean(YY, 0).t();           // colMeans, (N * 1) matrix
    YY = YY - repmat(alpha_Y.t(), T, 1); // (T * N) matrix
  }
  /* time fixed effects  */
  if (force == 2) {
    xi_Y = mean(YY, 1); // rowMeans, (N * 1) matrix
    YY = YY - repmat(xi_Y, 1, N);
  }
  if (force == 3) {
    alpha_Y = mean(YY, 0).t();
    xi_Y = mean(YY, 1);
    YY = YY - repmat(alpha_Y.t(), T, 1) - repmat(xi_Y, 1, N) + mu_Y;
  }

  List result;

  result.push_back(mu_Y, "mu_Y");
  result.push_back(YY, "YY");

  if (force == 1 || force == 3) {
    result.push_back(alpha_Y, "alpha_Y");
  }
  if (force == 2 || force == 3) {
    result.push_back(xi_Y, "xi_Y");
  }
  return (result);
}

/* Weighted Demean Outcome Matrix*/
/* return fixed effects */
// [[Rcpp::export]]
List Y_wdemean(const arma::mat& Y, const arma::mat& W, int force) {
  int T = Y.n_rows;
  int N = Y.n_cols;
  double mu_Y = 0;
  arma::mat alpha_Y(N, 1, arma::fill::zeros);
  arma::mat xi_Y(T, 1, arma::fill::zeros);
  arma::mat YY = Y;

  mu_Y = accu(YY % W) / accu(W);
  if (force == 0) {
    YY = YY - mu_Y;
  }

  /* unit fixed effects */
  if (force == 1) {
    alpha_Y = (sum(YY % W, 0) / sum(W, 0)).t(); // colMeans, (N * 1) matrix
    YY = YY - repmat(alpha_Y.t(), T, 1);        // (T * N) matrix
  }

  /* time fixed effects  */
  if (force == 2) {
    xi_Y = (sum(YY % W, 1) / sum(W, 1)); // rowMeans, (N * 1) matrix
    YY = YY - repmat(xi_Y, 1, N);
  }

  if (force == 3) {
    alpha_Y = (sum(YY % W, 0) / sum(W, 0)).t();
    xi_Y = (sum(YY % W, 1) / sum(W, 1));
    YY = YY - repmat(alpha_Y.t(), T, 1) - repmat(xi_Y, 1, N) + mu_Y;
  }

  List result;
  result["mu_Y"] = mu_Y;
  result["YY"] = YY;
  if (force == 1 || force == 3) {
    result["alpha_Y"] = alpha_Y;
  }
  if (force == 2 || force == 3) {
    result["xi_Y"] = xi_Y;
  }
  return (result);
}

/* estimate additive fe for unbalanced panel, without covariates */
// [[Rcpp::export]]
List fe_add(const arma::mat& alpha_Y, const arma::mat& xi_Y, double mu_Y, int T, int N,
            int force) {
  arma::mat FE_ad(T, N, arma::fill::zeros);
  double mu = 0;
  arma::mat alpha(N, 1, arma::fill::zeros);
  arma::mat xi(T, 1, arma::fill::zeros);

  mu = mu_Y;
  if (force == 1 || force == 3) {
    alpha = alpha_Y - mu_Y;
  }
  if (force == 2 || force == 3) {
    xi = xi_Y - mu_Y;
  }

  FE_ad = FE_ad + mu;

  if (force == 1 || force == 3) {
    FE_ad = FE_ad + repmat(alpha.t(), T, 1);
  }
  if (force == 2 || force == 3) {
    FE_ad = FE_ad + repmat(xi, 1, N);
  }

  List result;
  result.push_back(mu, "mu");
  result.push_back(FE_ad, "FE_ad");
  if (force == 1 || force == 3) {
    result.push_back(alpha, "alpha");
  }
  if (force == 2 || force == 3) {
    result.push_back(xi, "xi");
  }

  return (result);
}

/* SVD that stops with a clear message instead of returning empty factors.
   arma::svd() returns false when LAPACK's divide-and-conquer routine (the
   default, "dc") fails to converge, and leaves U, s and V empty; the callers
   then failed later in head_cols() or s(i) with "size out of bounds" / "index
   out of bounds". This happens on very unbalanced panels, where the EM
   imputation of missing cells can leave an ill-conditioned matrix. Retry with
   the standard routine ("std"), as the Armadillo documentation advises. */
void svd_checked(arma::mat& U, arma::vec& s, arma::mat& V, const arma::mat& X) {
  if (!X.is_finite()) {
    Rcpp::stop("Factor estimation failed: the matrix to decompose has non-finite "
               "values (the EM imputation of missing cells diverged). Try a "
               "smaller r or lambda, or a larger min.T0.");
  }
  if (arma::svd(U, s, V, X)) {
    return;
  }
  if (arma::svd(U, s, V, X, "std")) {
    return;
  }
  Rcpp::stop("Factor estimation failed: the singular value decomposition did "
             "not converge (an ill-conditioned matrix, often from a very "
             "unbalanced panel). Try a smaller r or lambda, or a larger min.T0.");
}

/* Obtain factors and loading given error */
// [[Rcpp::export]]
List panel_factor(const arma::mat& E, int r) {
  int T = E.n_rows;
  int N = E.n_cols;
  // At most min(T, N) factors exist. A larger r (e.g. more factors than
  // control units) used to fail in head_cols(); the R callers cap r first,
  // this clamp is the second guard.
  int r_use = std::min(r, std::min(T, N));
  if (r_use < 0) {
    r_use = 0;
  }
  arma::mat factor(T, r_use, arma::fill::zeros);
  arma::mat lambda(N, r_use, arma::fill::zeros);
  arma::mat FE(T, N, arma::fill::zeros);
  arma::mat VNT(r_use, r_use, arma::fill::zeros);
  if (r_use == 0) {
    List result;
    result.push_back(lambda, "lambda");
    result.push_back(factor, "factor");
    result.push_back(VNT, "VNT");
    result.push_back(FE, "FE");
    return (result);
  }
  arma::mat U;
  arma::vec s;
  arma::mat V;
  if (T < N) {
    /*arma::mat EE = E * E.t() /(N * T) ;
    arma::eig_sym(s, U, EE) ;
    factor = U.tail_cols(r) * sqrt(double(T)) ;
    lambda = E.t() * factor/T ;
    VNT = diagmat(s.tail_rows(r)) ;*/
    arma::mat EE = E * E.t() / (N * T);
    svd_checked(U, s, V, EE);
    factor = U.head_cols(r_use) * sqrt(double(T));
    lambda = E.t() * factor / T;
    VNT = diagmat(s.head_rows(r_use));
  } else {
    /*arma::mat EE = E.t() * E / (N * T) ;
    arma::eig_sym(s, U, EE) ;
    lambda = U.tail_cols(r) * sqrt(double(N)) ;
    factor = E * lambda / N ;
    VNT = diagmat(s.tail_rows(r)) ;*/
    arma::mat EE = E.t() * E / (N * T);
    svd_checked(U, s, V, EE);
    lambda = U.head_cols(r_use) * sqrt(double(N));
    factor = E * lambda / N;
    VNT = diagmat(s.head_rows(r_use));
  }
  FE = factor * lambda.t();
  List result;
  result.push_back(lambda, "lambda");
  result.push_back(factor, "factor");
  result.push_back(VNT, "VNT");
  result.push_back(FE, "FE");
  return (result);
}

/* Obtain interactive fe directly */
// [[Rcpp::export]]
arma::mat panel_FE(const arma::mat& E, double lambda, int hard) {
  int T = E.n_rows;
  int N = E.n_cols;
  int r = T;
  if (T >= N) {
    r = N;
  }

  arma::mat FE(T, N, arma::fill::zeros);
  arma::mat D(r, r, arma::fill::zeros);
  arma::mat U;
  arma::vec s;
  arma::mat V;
  svd_checked(U, s, V, E / (T * N));

  for (int i = 0; i < r; i++) {
    if (s(i) > lambda) {
      if (hard == 1) {
        D(i, i) = s(i); // hard impute
      } else {
        D(i, i) = s(i) - lambda; // soft impute
      }
    } else {
      D(i, i) = 0;
    }
  }
  if (T >= N) {
    arma::mat UU = U.cols(0, r - 1);
    FE = UU * D * V.t() * (T * N);
  } else {
    arma::mat VV = V.cols(0, r - 1);
    FE = U * D * VV.t() * (T * N);
  }
  return (FE);
}

/* The constant of a complete matrix E (T x N) in a model with this constant and r
 * factors, by least squares.
 *
 * Taking out the mean of E first and then the factors is not least squares: when a
 * factor and its loadings have means other than zero, so has their product, and the
 * mean of E contains it. Unit and period means do not have this problem, because the
 * factors that are left after taking them out are still r factors.
 *
 * With E0 = E - mean(E), the sum of squares of the best fit with constant c is the sum
 * of the squared singular values of E0 - c after the r-th. It has the same limit for
 * c -> Inf and c -> -Inf, namely the fit with unit effects, period effects and r - 1
 * factors: a large constant and one factor can stand for unit and period effects. So
 * the search is over the angle x with c = s * tan(x), where s is the standard deviation
 * of E0. The angles form a circle: its two ends, -pi/2 and pi/2, are the same point.
 *
 * c is at most MOST_CONSTANT * s, where the fit differs from the limit by about 1e-4 * s. */
static const double MOST_CONSTANT = 1e4;

struct ConstantPoint {
  double x;     // the angle; it can be more than one turn away
  double value; // the sum of squares there
  double slope; // its derivative with respect to x
};

struct ConstantSearch {
  arma::mat A;   // E0 * E0' (or E0' * E0 when E has more rows than columns)
  arma::vec sum; // the row sums of E0 (or its column sums)
  double other;  // the number of columns (or rows)
  double total;  // the sum of squares of E0
  double s;
  int r;
  double most; // the largest angle

  double inside(double x) const { // the same point of the circle, not too close to its ends
    x -= M_PI * std::floor(x / M_PI + 0.5);
    return std::max(-most, std::min(most, x));
  }
  // The rounding error of a value or a slope. It grows with the square of the constant,
  // because the eigenvalues that count are then small next to the largest one.
  double rounding(double x) const {
    const double t = std::tan(inside(x));
    return (1e-14 + 1e-15 * t * t) * total;
  }
  bool flat(const ConstantPoint& p) const {
    return std::abs(p.slope) <= 1e-11 * total + rounding(p.x);
  }
  // The slope follows from the eigenvectors after the r-th: a small change of c does not
  // change the value through them.
  bool at(double x, ConstantPoint& p) const {
    const double t = std::tan(inside(x)), c = s * t;
    arma::mat B = A;
    B.each_col() -= c * sum;
    B.each_row() -= c * sum.t();
    B += c * c * other;
    arma::vec val;
    arma::mat vec;
    // (B is symmetric up to rounding; at a large scale Armadillo prints a warning about that)
    if (!arma::eig_sym(val, vec, arma::symmatu(B))) {
      return false;
    }
    const arma::uword rest = B.n_rows - r; // the eigenvalues come in ascending order
    const arma::rowvec one = arma::sum(vec.head_cols(rest), 0);
    const arma::rowvec sums = sum.t() * vec.head_cols(rest);
    p.x = x;
    p.value = std::max(0.0, arma::accu(val.head(rest)));
    p.slope = -2 * (arma::dot(sums, one) - c * other * arma::dot(one, one)) * s * (1 + t * t);
    return std::isfinite(p.value) && std::isfinite(p.slope);
  }
  bool search(ConstantPoint& p, double& bend) const;
};

/* From p downhill to the nearest minimum, a zero of the slope. `bend` is how fast the
 * slope changed on the way in the last search (0: not known) and gives the first step.
 * The value at the end is never higher than at the start, up to rounding error. */
bool ConstantSearch::search(ConstantPoint& p, double& bend) const {
  const ConstantPoint start = p;
  if (flat(p)) {
    return true;
  }
  const double end = inside(p.x);
  if (std::abs(end) >= most && p.slope * end < 0) {
    // At one end of the circle, and downhill is beyond it: go on from the other end, or
    // stay here when downhill from there is back again.
    ConstantPoint q;
    if (!at(-end, q)) {
      return false;
    }
    if (q.slope * q.x < 0 || flat(q)) {
      return true;
    }
    p = q;
  }

  // Two points, a and b, with the minimum between them.
  const double way = p.slope < 0 ? 1 : -1;
  const double longest = M_PI / 8;
  double step = bend > 0 ? std::max(1e-10, std::min(longest, 1.2 * std::abs(p.slope) / bend)) : 0.02;
  ConstantPoint a = p, b = p;
  for (int k = 0;; k++) {
    if (k == 60) {
      p = start;
      return true;
    }
    if (!at(a.x + way * step, b)) {
      return false;
    }
    if (flat(b) || b.slope * way > 0) {
      break;
    }
    if (b.value > a.value + rounding(a.x) + rounding(b.x)) {
      step /= 4; // past a minimum and a maximum
      continue;
    }
    const double less = std::abs(a.slope) - std::abs(b.slope);
    const double guess = less > 0 ? 1.2 * std::abs(b.slope) * step / less : 4 * step;
    step = std::min(longest, std::max(step, std::min(4 * step, guess)));
    a = b;
  }

  // The zero of the slope between them, by the secant. When one side stays where it is,
  // its slope counts half (the Illinois rule), so that both sides close in.
  ConstantPoint lowest = b.value < a.value ? b : a;
  double slope_a = a.slope;
  p = b;
  for (int k = 0; k < 60 && !flat(p) && std::abs(b.x - a.x) > 1e-13; k++) {
    if (!at(b.x - b.slope * (b.x - a.x) / (b.slope - slope_a), p)) {
      return false;
    }
    if (p.slope * b.slope < 0) {
      a = b;
      slope_a = b.slope;
    } else {
      slope_a /= 2;
    }
    b = p;
    if (p.value < lowest.value) {
      lowest = p;
    }
  }
  if (start.value < lowest.value) {
    lowest = start;
  }
  if (p.value > lowest.value + rounding(lowest.x) + rounding(p.x)) {
    p = lowest;
  }
  const double moved = std::abs(p.x - start.x);
  if (moved > 0 && moved < longest) {
    bend = std::abs(p.slope - start.slope) / moved;
  }
  return true;
}

/* `start` is where the search starts and ends. Without a start (a new ConstantStart) it
 * first tries angles over the whole circle. */
double factor_constant(const arma::mat& E, int r, ConstantStart& start) {
  const double m = arma::accu(E) / E.n_elem;
  if (start.mean_only) {
    return m;
  }
  const arma::mat E0 = E - m;
  ConstantSearch f;
  f.total = arma::accu(E0 % E0);
  f.s = std::sqrt(f.total / E.n_elem);
  f.r = r;
  f.most = std::atan(MOST_CONSTANT);
  if (r <= 0 || r >= static_cast<int>(std::min(E.n_rows, E.n_cols)) || !std::isfinite(f.total) ||
      f.s <= 1e-13 * std::abs(m)) {
    return m; // nothing is left for the constant to improve
  }
  if (E.n_rows < E.n_cols) {
    f.A = E0 * E0.t();
    f.sum = arma::sum(E0, 1);
    f.other = E.n_cols;
  } else {
    f.A = E0.t() * E0;
    f.sum = arma::sum(E0, 0).t();
    f.other = E.n_rows;
  }

  const bool everywhere = !std::isfinite(start.angle);
  ConstantPoint p;
  if (!f.at(everywhere ? 0 : start.angle, p)) {
    return m;
  }
  if (everywhere) {
    const int points = 32;
    for (int i = 1; i < points; i++) {
      ConstantPoint q;
      if (f.at(f.inside(i * M_PI / points), q) &&
          q.value < p.value - 1e-10 * f.total - f.rounding(q.x)) {
        p = q;
      }
    }
  }
  ConstantPoint best = p;
  if (!f.search(best, start.bend)) {
    best = p;
  }
  start.angle = f.inside(best.x);
  return m + f.s * std::tan(start.angle);
}

/* The factors of E - constant, with the constant that factor_constant() left at `start`.
 * panel_factor() takes them from the matrix times itself. Next to a very large constant that
 * is not exact enough for the smaller factors, so they then come from the matrix. */
List factors_with_constant(const arma::mat& E, double constant, int r, const ConstantStart& start) {
  const arma::mat EE = E - constant;
  arma::mat U, V;
  arma::vec s;
  if (!std::isfinite(start.angle) || std::abs(std::tan(start.angle)) <= 100 ||
      !arma::svd_econ(U, s, V, EE)) {
    return panel_factor(EE, r);
  }
  const double T = E.n_rows, N = E.n_cols;
  const arma::mat factor = U.head_cols(r) * std::sqrt(T);
  const arma::mat lambda = V.head_cols(r) * arma::diagmat(s.head(r)) / std::sqrt(T);
  List result;
  result["lambda"] = lambda;
  result["factor"] = factor;
  result["VNT"] = arma::mat(arma::diagmat(arma::square(s.head(r)) / (N * T)));
  result["FE"] = arma::mat(factor * lambda.t());
  return result;
}

/* factor analysis: mu add ife*/
// [[Rcpp::export]]
List ife(const arma::mat& E, int force,
         int mc, // whether pac or mc method
         int r, int hard, double lambda) {
  ConstantStart start;
  return ife_from(E, force, mc, r, hard, lambda, start);
}

/* The same. In a model with a constant and factors but no unit or period effects,
 * the search for the constant starts at `start` and leaves the solution there (see
 * factor_constant()). */
List ife_from(const arma::mat& E, int force, int mc, int r, int hard, double lambda,
              ConstantStart& start) {
  int T = E.n_rows;
  int N = E.n_cols;

  arma::mat VNT(r, r);
  arma::mat EE(T, N, arma::fill::zeros);
  arma::mat FE_add_use(T, N, arma::fill::zeros);
  arma::mat FE_inter_use(T, N, arma::fill::zeros);
  arma::mat FE(T, N, arma::fill::zeros);

  arma::mat F(T, r, arma::fill::zeros);
  arma::mat L(N, r, arma::fill::zeros);

  double mu_E = 0;
  arma::mat alpha_E(N, 1, arma::fill::zeros);
  arma::mat xi_E(T, 1, arma::fill::zeros);

  double mu = 0;
  arma::mat alpha(N, 1, arma::fill::zeros);
  arma::mat xi(T, 1, arma::fill::zeros);

  List E_ad;
  List E_fe_ad;
  List pf;
  E_ad = Y_demean(E, force);
  EE = as<arma::mat>(E_ad["YY"]);
  mu_E = as<double>(E_ad["mu_Y"]);
  if (force == 1 || force == 3) {
    alpha_E = as<arma::mat>(E_ad["alpha_Y"]);
  }
  if (force == 2 || force == 3) {
    xi_E = as<arma::mat>(E_ad["xi_Y"]);
  }
  E_fe_ad = fe_add(alpha_E, xi_E, mu_E, T, N, force);
  FE_add_use = as<arma::mat>(E_fe_ad["FE_ad"]); // additive fe

  const bool joint = force == 0 && mc == 0 && r > 0;
  double constant = 0;
  if (joint) {
    constant = factor_constant(E, r, start);
    FE_add_use.fill(constant);
  }

  if (r > 0) {
    if (mc == 0) {
      pf = joint ? factors_with_constant(E, constant, r, start) : panel_factor(EE, r);
      F = as<arma::mat>(pf["factor"]);
      L = as<arma::mat>(pf["lambda"]);
      VNT = as<arma::mat>(pf["VNT"]);
      FE_inter_use = F * L.t(); // interactive fe
    } else {
      FE_inter_use = panel_FE(EE, lambda, hard);
    }
  }

  FE = FE_add_use + FE_inter_use;

  List result;

  mu = joint ? constant : as<double>(E_fe_ad["mu"]);
  result.push_back(mu, "mu");
  result.push_back(FE, "FE");
  if (force == 1 || force == 3) {
    alpha = as<arma::mat>(E_fe_ad["alpha"]);
    result.push_back(alpha, "alpha");
  }
  if (force == 2 || force == 3) {
    xi = as<arma::mat>(E_fe_ad["xi"]);
    result.push_back(xi, "xi");
  }
  if (r > 0) {
    if (mc == 0) {
      result.push_back(L, "lambda");
      result.push_back(F, "factor");
      result.push_back(VNT, "VNT");
    }
    if (joint) {
      // The loops compare this part between rounds. The constant and the mean of the
      // factors' part can change together without changing the fit.
      FE_inter_use = FE - arma::accu(FE) / (T * N);
    }
    result.push_back(FE_inter_use, "FE_inter_use");
  }
  return (result);
}
