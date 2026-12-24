#include "fect.h"
#include <algorithm>

// functions for fixed effects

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
  result["mu"] = mu;
  result["FE_ad"] = FE_ad;
  if (force == 1 || force == 3) {
    result["alpha"] = alpha;
  }
  if (force == 2 || force == 3) {
    result["xi"] = xi;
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
    result["lambda"] = lambda;
    result["factor"] = factor;
    result["VNT"] = VNT;
    result["FE"] = FE;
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
  result["lambda"] = lambda;
  result["factor"] = factor;
  result["VNT"] = VNT;
  result["FE"] = FE;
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
 * of the squared singular values of E0 - c after the r-th. It is smooth in c and has
 * the same limit for c -> Inf and c -> -Inf, namely the fit with unit effects, period
 * effects and r - 1 factors: a large constant and one factor can stand for unit and period
 * effects. So this function searches over the angle x with c = s * tan(x), where s is the
 * standard deviation of E0, and the two ends are neighbors. The derivative of the sum of squares at a given c
 * follows from the left singular vectors after the r-th.
 *
 * `angle` is where the search starts and ends; NaN means to try angles over the whole
 * circle first. c is at most MOST_CONSTANT * s, where the fit equals its limit for all
 * practical purposes and is still exact. */
static const double MOST_CONSTANT = 1e4;

struct ConstantSearch {
  arma::mat A;   // E0 * E0' (or E0' * E0 when E has more rows than columns)
  arma::vec sum; // the row sums of E0 (or its column sums)
  double other;  // the number of columns (or rows)
  double s;
  int r;
  double most; // the largest angle

  double inside(double x) const { // the same point of the circle, not too close to the ends
    x -= M_PI * std::floor(x / M_PI + 0.5);
    return std::max(-most, std::min(most, x));
  }
  // The sum of squares at the angle x, and its derivative with respect to x.
  bool at(double x, double& value, double& slope) const {
    const double c = s * std::tan(x);
    arma::mat B = A;
    B.each_col() -= c * sum;
    B.each_row() -= c * sum.t();
    B += c * c * other;
    arma::vec val;
    arma::mat vec;
    if (!arma::eig_sym(val, vec, B)) {
      return false;
    }
    const arma::uword rest = B.n_rows - r; // the eigenvalues come in ascending order
    value = std::max(0.0, arma::accu(val.head(rest)));
    const arma::rowvec one = arma::sum(vec.head_cols(rest), 0);
    const arma::rowvec total = sum.t() * vec.head_cols(rest);
    slope = -2 * (arma::dot(total, one) - c * other * arma::dot(one, one)) * s *
            (1 + std::tan(x) * std::tan(x));
    return std::isfinite(value) && std::isfinite(slope);
  }
};

double factor_constant(const arma::mat& E, int r, double& angle) {
  const double m = arma::accu(E) / E.n_elem;
  const arma::mat E0 = E - m;
  const double total = arma::accu(E0 % E0);
  ConstantSearch f;
  f.s = std::sqrt(total / E.n_elem);
  f.r = r;
  f.most = std::atan(MOST_CONSTANT);
  if (r <= 0 || r >= static_cast<int>(std::min(E.n_rows, E.n_cols)) || !std::isfinite(total) ||
      f.s <= 1e-13 * std::abs(m) || total == 0) {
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

  double x = std::isfinite(angle) ? f.inside(angle) : 0;
  double value, slope;
  if (!f.at(x, value, slope)) {
    return m;
  }
  if (!std::isfinite(angle)) {
    const int points = 32;
    for (int i = 1; i < points; i++) {
      const double x_i = f.inside(i * M_PI / points);
      const double rounding = 1e-14 * (1 + std::tan(x_i) * std::tan(x_i)) * total;
      double value_i, slope_i;
      if (f.at(x_i, value_i, slope_i) && value_i < value - 1e-10 * total - rounding) {
        x = x_i;
        value = value_i;
        slope = slope_i;
      }
    }
  }

  // From here downhill to the nearest minimum: a zero of the slope. Steps follow the secant
  // of the last two slopes; once the zero is between two points, they stay between them.
  const double flat = 1e-11 * total;
  double step = -(slope > 0 ? 1 : -1) * 0.02;
  double low = 0, high = 0; // the last point on each side of the zero
  double slope_low = 0, slope_high = 0;
  bool below = false, above = false;
  for (int k = 0; k < 60 && std::abs(slope) > flat; k++) {
    if (slope < 0) {
      low = x;
      slope_low = slope;
      below = true;
    } else {
      high = x;
      slope_high = slope;
      above = true;
    }
    if (below && above) {
      if (std::abs(high - low) < 1e-12) {
        break;
      }
      // (the midpoint every third time, so that both ends move)
      const double cut = k % 3 == 2 ? 0.5 : slope_low / (slope_low - slope_high);
      step = low + std::max(0.001, std::min(0.999, cut)) * (high - low) - x;
    }
    double x_new = x + step, value_new, slope_new;
    // (x is not brought back into the first turn of the circle, so that low and high stay in order)
    if (!f.at(f.inside(x_new), value_new, slope_new)) {
      break;
    }
    if (!(below && above) && slope_new * slope > 0) {
      // not past the minimum yet: the secant, but at most four times the last step
      const double secant = slope_new != slope ? -slope_new * step / (slope_new - slope) : 4 * step;
      step = secant * step > 0 ? std::copysign(std::min(std::abs(secant) * 1.01, 4 * std::abs(step)), step)
                               : 4 * step;
      if (std::abs(x_new - x) >= M_PI / 4 || std::abs(step) > M_PI / 8) {
        step = std::copysign(M_PI / 8, step);
      }
    }
    x = x_new;
    value = value_new;
    slope = slope_new;
  }
  angle = f.inside(x);
  return m + f.s * std::tan(angle);
}

/* factor analysis: mu add ife*/
// [[Rcpp::export]]
List ife(const arma::mat& E, int force,
         int mc, // whether pac or mc method
         int r, int hard, double lambda) {
  double angle = arma::datum::nan;
  return ife_from(E, force, mc, r, hard, lambda, angle);
}

/* The same. In a model with a constant and factors but no unit or period effects,
 * the search for the constant starts at `angle` and leaves the solution there (see
 * factor_constant()). */
List ife_from(const arma::mat& E, int force, int mc, int r, int hard, double lambda,
              double& angle) {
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
    constant = factor_constant(E, r, angle);
    EE = E - constant;
    FE_add_use.fill(constant);
  }

  if (r > 0) {
    if (mc == 0) {
      pf = panel_factor(EE, r);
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
  result["mu"] = mu;
  result["FE"] = FE;
  if (force == 1 || force == 3) {
    alpha = as<arma::mat>(E_fe_ad["alpha"]);
    result["alpha"] = alpha;
  }
  if (force == 2 || force == 3) {
    xi = as<arma::mat>(E_fe_ad["xi"]);
    result["xi"] = xi;
  }
  if (r > 0) {
    if (mc == 0) {
      result["lambda"] = L;
      result["factor"] = F;
      result["VNT"] = VNT;
    }
    if (joint) {
      // The loops compare this part between rounds. The constant and the mean of the
      // factors' part can change together without changing the fit.
      FE_inter_use = FE - arma::accu(FE) / (T * N);
    }
    result["FE_inter_use"] = FE_inter_use;
  }
  return (result);
}
