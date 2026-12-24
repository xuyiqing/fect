#include "fect.h"

// core cfe model function

/* Complex Fixed Effects: ub
 *
 * fit_init: optional warm-start matrix (TT x N). Forwarded to cfe_iter to
 *   replace the default `fit = Y0` initialization. See cfe_iter docstring
 *   and ref/v242-warm-start-investigation/partial-warm-design.md.
 */
// [[Rcpp::export]]
List complex_fe_ub(
    const arma::mat& Y, const arma::mat& Y0, const arma::cube& X_covariates, const arma::cube& X_extra_FE,
    const arma::cube& X_Z, const arma::cube& X_Q, const arma::cube& X_gamma, const arma::cube& X_kappa,
    Rcpp::List Zgamma_id, Rcpp::List kappaQ_id, const arma::mat& I, const arma::mat& W_in,
    const arma::mat& beta0,
    int r, // r > 0, the outcome has a factor-type fixed effect; r = 0 else
    int force, double tol = 1e-5, int max_iter = 1000,
    Rcpp::Nullable<Rcpp::NumericMatrix> fit_init = R_NilValue) {

  arma::mat W = W_in;
  /* Dimensions */
  int T = Y.n_rows;
  int N = Y.n_cols;
  int p = X_covariates.n_slices;
  double obs = accu(I);
  int niter = 0;
  arma::mat factor;
  arma::mat lambda;
  arma::mat VNT;
  arma::mat beta;
  arma::mat U;
  double mu = 0;
  arma::mat alpha(N, 1, arma::fill::zeros);
  arma::mat xi(T, 1, arma::fill::zeros);
  arma::mat fit(T, N, arma::fill::zeros);
  double sigma2 = 0;
  double IC = 0;
  arma::mat invXX;
  arma::mat xtimeinvinv;
  arma::mat xtimetrendinv;
  int use_weight;
  arma::mat WI;
  int burn_in = 0;

  if (Y.n_rows == W.n_rows && Y.n_cols == W.n_cols) {
    use_weight = 1;
    W = W / W.max();
    WI = W % I;
  } else {
    use_weight = 0;
  }

  /* duplicate data */
  arma::mat YY = Y;
  arma::cube XX = X_covariates;
  arma::mat Y0_use = Y0;
  const double mean_Y = center_outcome(YY, Y0_use, I, fit_init);
  /* check if XX has enough variation */
  int p1 = p;
  arma::mat X_invar(p, 1, arma::fill::zeros); // =1 if invar

  int flag_var;
  int j = 0;
  for (int i = 0; i < p1; i++) {
    flag_var = !XX.slice(i).is_zero() ? 0 : 1; // whatever its unit of measurement
    if (flag_var) {
      XX.shed_slice(i);
      X_invar(j, 0) = 1;
      i--;
      p1--;
    }
    j++;
  }

  int validX = 1;
  if (p1 == 0) {
    validX = 0;
  }
  const CovarMeans means = covar_center(XX, I, force, beta0, Y0_use, fit_init);

  /* Main Algorithm */

  /* starting value:  the OLS estimator */
  if (use_weight == 1) {
    invXX = wXXinv(XX, W);
  } else {
    invXX = XXinv(XX); // compute (X'X)^{-1}, outside beta iteration
  }

  /* Z and the kappa labels are unit-level, Q and the gamma labels
   * period-level (#168): read each once, from arrays R fills so that they
   * do not vary along the other dimension (checked). */
  arma::mat Z = cfe_unit_level(X_Z, "X_Z");                 // N x p_z
  arma::mat kappa_labels = cfe_unit_level(X_kappa, "X_kappa"); // N x p_kappa
  arma::mat Q = cfe_period_level(X_Q, "X_Q").t();           // p_q x T
  arma::mat gamma_labels = cfe_period_level(X_gamma, "X_gamma"); // T x p_gamma

  List none; // the model without factors (see take_out())
  arma::mat beta_start = beta0;
  // (the folds of a cross-validation ask for a looser tolerance, which large
  // effects make too loose for the scores)
  const double tol_none = std::min(tol, 1e-5);
  if (r > 0) {
    none = cfe_iter(XX, invXX, X_extra_FE, Z, Q, gamma_labels, kappa_labels,
                    Zgamma_id, kappaQ_id, YY, Y0_use, I, W, beta0, force, 0,
                    tol_none, max_iter, R_NilValue);
    take_out(none, I, YY, Y0_use, fit_init);
    beta_start.zeros();
  }

  List cfe =
      cfe_iter(XX, invXX, X_extra_FE, Z, Q, gamma_labels, kappa_labels,
                Zgamma_id, kappaQ_id, YY, Y0_use, I, W, beta_start, force, r,
                r > 0 ? tol : tol_none, max_iter, fit_init);
  if (r > 0) {
    put_back(none, cfe);
  }

  mu = as<double>(cfe["mu"]);
  beta = as<arma::mat>(cfe["beta"]);
  U = as<arma::mat>(cfe["e"]);
  fit = as<arma::mat>(cfe["fit"]);
  if (use_weight == 1) {
    burn_in = as<int>(cfe["burn_in"]);
  }
  factor = as<arma::mat>(cfe["factor"]);
  lambda = as<arma::mat>(cfe["lambda"]);
  VNT = as<arma::mat>(cfe["VNT"]);

  if (force == 1 || force == 3) {
    alpha = as<arma::mat>(cfe["alpha"]);
  }
  if (force == 2 || force == 3) {
    xi = as<arma::mat>(cfe["xi"]);
  }
  niter = as<int>(cfe["niter"]);
  covar_restore(means, beta, force, mu, alpha, xi, fit);
  mu += mean_Y;
  fit += mean_Y;

  /* sigma2 and IC */
  // number of estimated parameters
  double np = r * (N + T) - pow(double(r), 2) + p1 + 1;
  if (force == 1) {
    np = np + (N - 1) - r;
  } else if (force == 2) {
    np = np + (T - 1) - r;
  } else if (force == 3) {
    np = np + (N - 1) + (T - 1) - 2 * r;
  }

  sigma2 = trace(U * U.t()) / (obs - np);

  IC = log(sigma2) + np * log(obs) / (obs);

  // PC criterion in Li 2018
  // mean squared error
  double mse = trace(U * U.t()) / obs;

  double m1 = 0;
  if (N < 60) {
    m1 = 60 - N;
  }
  double m2 = 0;
  if (T < 60) {
    m2 = 60 - T;
  }

  double C = (N + m1) * (T + m2) / obs;
  double PC = mse + r * sigma2 * C * (N + T) / (N * T) *
                        log(double(N * T) / double(N + T));
  //-------------------------------#
  // Storage
  //-------------------------------#

  List output;

  if (p > 0) {
    arma::mat beta_total(p, 1);

    if (p > p1) {
      int j4 = 0;
      for (int i = 0; i < p; i++) {
        if (X_invar(i, 0) == 1) {
          beta_total(i, 0) = arma::datum::nan;
        } else {
          beta_total(i, 0) = beta(j4, 0);
          j4++;
        }
      }
    } else {
      beta_total = beta;
    }
    output["beta"] = beta_total;
  }

  output["mu"] = mu;
  output["fit"] = fit;

  output["niter"] = niter;
  if (force == 1 || force == 3) {
    output["alpha"] = alpha;
  }
  if (force == 2 || force == 3) {
    output["xi"] = xi;
  }
  if (r > 0) {
    output["factor"] = factor;
    output["lambda"] = lambda;
    output["VNT"] = VNT;
    if (use_weight == 1) {
      output["burn_in"] = burn_in;
    }
  }
  output["residuals"] = U;
  output["sigma2"] = sigma2;
  output["IC"] = IC;
  output["PC"] = PC;
  output["validX"] = validX;
  output["gamma"] = cfe["gamma"];
  output["kappa"] = cfe["kappa"];
  return (output);
}
