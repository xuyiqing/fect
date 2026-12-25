#include "fect.h"

// sub-functions for unbalanced ife model

/* Obtain additive fe for ub data; assume r=0, without covar */
// [[Rcpp::export]]
List fe_ad_iter(const arma::mat& Y, const arma::mat& Y0, const arma::mat& I, const arma::mat& W, int force,
                double tolerate, int max_iter = 500) {

  int T = Y.n_rows;
  int N = Y.n_cols;
  double mu = 0;
  double dif = 1.0;
  int niter = 0;
  int use_weight;

  if (Y.n_rows == W.n_rows && Y.n_cols == W.n_cols) {
    use_weight = 1;
  } else {
    use_weight = 0;
  }

  arma::mat fit = Y0; // initial value
  arma::mat fit_old = Y0;
  arma::mat alpha(N, 1, arma::fill::zeros);
  arma::mat xi(T, 1, arma::fill::zeros);
  double mu_Y = 0;
  arma::mat alpha_Y(N, 1, arma::fill::zeros);
  arma::mat xi_Y(T, 1, arma::fill::zeros);

  arma::mat e(T, N, arma::fill::zeros); // residual
  arma::mat YY = Y;
  const double noise = 1e-12 * arma::norm(Y, "fro");

  List Y_ad;
  List Y_fe_ad;

  while (dif > tolerate && niter <= max_iter) {
    if (use_weight == 1) {
      YY = wE_adj(Y, fit, W, I); // e step: expeactation
    } else {
      YY = E_adj(Y, fit, I);
    }

    Y_ad = Y_demean(YY, force);

    mu_Y = as<double>(Y_ad["mu_Y"]);
    if (force == 1 || force == 3) {
      alpha_Y = as<arma::mat>(Y_ad["alpha_Y"]);
    }
    if (force == 2 || force == 3) {
      xi_Y = as<arma::mat>(Y_ad["xi_Y"]);
    }

    Y_fe_ad = fe_add(alpha_Y, xi_Y, mu_Y, T, N, force); // m step: estimate fe

    fit = as<arma::mat>(Y_fe_ad["FE_ad"]);

    // (an unweighted fit starts at its solution)
    dif = use_weight == 1 ? fit_change_rest(fit, fit_old, Y, I, W, use_weight, noise)
                          : fit_change(fit, fit_old, W, use_weight, noise);

    fit_old = fit;

    niter = niter + 1;
  }
  e = FE_adj(Y - fit, I); // (YY is a weighted average of Y and the fit in weighted fits)

  List result;
  mu = as<double>(Y_fe_ad["mu"]);
  result["mu"] = mu;

  result["fit"] = fit;
  result["niter"] = niter;
  result["dif"] = dif; // relative change at the last round (compared with tol)
  result["max_iter"] = max_iter; // the round cap this loop applies (max.iteration since 2.4.8)
  result["e"] = e;
  if (force == 1 || force == 3) {
    alpha = as<arma::mat>(Y_fe_ad["alpha"]);
    result["alpha"] = alpha;
  }
  if (force == 2 || force == 3) {
    xi = as<arma::mat>(Y_fe_ad["xi"]);
    result["xi"] = xi;
  }
  return (result);
}

/* Obtain additive fe for ub data; assume r=0, with covariates */
// [[Rcpp::export]]
List fe_ad_covar_iter(const arma::cube& XX, const arma::mat& xxinv, const arma::mat& Y, const arma::mat& Y0,
                      const arma::mat& I, const arma::mat& beta0, const arma::mat& W, int force,
                      double tolerate, int max_iter = 500) {
  int T = Y.n_rows;
  int N = Y.n_cols;
  int p = XX.n_slices;
  double dif = 1.0;
  int niter = 0;
  int use_weight;

  if (Y.n_rows == W.n_rows && Y.n_cols == W.n_cols) {
    use_weight = 1;
  } else {
    use_weight = 0;
  }

  arma::mat beta(p, 1, arma::fill::zeros);
  if (p >= 0 && beta0.n_rows == static_cast<arma::uword>(p)) {
    beta = beta0;
  }

  double mu = 0;
  arma::mat fit(T, N, arma::fill::zeros);
  arma::mat fit_old(T, N, arma::fill::ones);

  arma::mat alpha(N, 1, arma::fill::zeros);
  arma::mat xi(T, 1, arma::fill::zeros);
  arma::mat YY = Y;
  const double noise = 1e-12 * arma::norm(Y, "fro");
  arma::mat U(T, N, arma::fill::zeros);
  arma::mat e(T, N, arma::fill::zeros); // residual

  List ife_inner;
  arma::mat covar_fit(T, N, arma::fill::zeros);
  for (int i = 0; i < p; i++) {
    covar_fit = covar_fit + XX.slice(i) * beta(i);
  }

  fit = Y0;
  fit_old = fit;
  arma::mat FE = fit - covar_fit; // initial fixed effects

  while (dif > tolerate && niter <= max_iter) {

    YY = E_adj(Y, fit, I);
    // m1: estimate beta
    if (use_weight == 1) {
      beta = wpanel_beta(XX, xxinv, W, YY, FE); //  xxinv is xwxinv
    } else {
      beta = panel_beta(XX, xxinv, YY, FE);
    }

    covar_fit.zeros();
    for (int i = 0; i < p; i++) {
      covar_fit = covar_fit + XX.slice(i) * beta(i);
    }

    // m2: estimate interactive fe, additive fe, and mu
    if (use_weight == 1) {
      U = wE_adj(YY - covar_fit, FE, W, I); // e step: expeactation
    } else {
      U = E_adj(YY - covar_fit, FE, I);
    }

    ife_inner = ife(U, force, 0, 0, 0, 0);

    FE = as<arma::mat>(ife_inner["FE"]); // overall fe
    fit = covar_fit + FE;

    // (an unweighted fit starts at its solution)
    dif = use_weight == 1 ? fit_change_rest(fit, fit_old, Y, I, W, use_weight, noise)
                          : fit_change(fit, fit_old, W, use_weight, noise);

    fit_old = fit;
    niter = niter + 1;
  }
  e = FE_adj(Y - fit, I); // (YY is a weighted average of Y and the fit in weighted fits)

  List result;
  mu = as<double>(ife_inner["mu"]);
  result["mu"] = mu;

  result["fit"] = fit;
  result["niter"] = niter;
  result["dif"] = dif; // relative change at the last round (compared with tol)
  result["max_iter"] = max_iter; // the round cap this loop applied
  result["e"] = e;
  if (p > 0) {
    result["beta"] = beta;
  }
  if (force == 1 || force == 3) {
    alpha = as<arma::mat>(ife_inner["alpha"]);
    result["alpha"] = alpha;
  }
  if (force == 2 || force == 3) {
    xi = as<arma::mat>(ife_inner["xi"]);
    result["xi"] = xi;
  }
  return (result);
}

/* Obtain additive fe for ub data; assume r>0 but p=0
 *
 * fit_init: optional warm-start matrix (TT x N) to seed the EM loop
 *   from the prediction surface of a previous fit (typically the main
 *   real-data fit, when this function is called inside a bootstrap
 *   replicate). If non-null and dimensions match Y, replaces the
 *   default `fit = Y0` initialization. NULL (default) preserves the
 *   pre-2.4.2 cold-start behavior. See statsclaw-workspace/fect/ref/
 *   warm-start-audit-2026-05-01.md for the statistical justification
 *   (prediction surface uniquely identified for IFE / MC; warm-start
 *   is variance-neutral).
 */
// [[Rcpp::export]]
List fe_ad_inter_iter(const arma::mat& Y, const arma::mat& Y0, const arma::mat& I, const arma::mat& W,
                      int force,
                      int mc, // whether pca or mc method
                      int r, int hard, double lambda, double tolerate,
                      int max_iter = 1000,
                      Rcpp::Nullable<Rcpp::NumericMatrix> fit_init = R_NilValue) {
  int T = Y.n_rows;
  int N = Y.n_cols;
  double mu = 0;
  double dif = 1.0;
  int niter = 0;
  int validF = 1; // whether has a factor structure
  int use_weight;
  int r_burnin;
  int d;
  if (T <= N) {
    d = T;
  } else {
    d = N;
  }

  if (Y.n_rows == W.n_rows && Y.n_cols == W.n_cols) {
    use_weight = 1;
  } else {
    use_weight = 0;
  }

  arma::mat VNT(r, r);
  arma::mat FE_inter_use(T, N, arma::fill::zeros);
  arma::mat fit(T, N, arma::fill::zeros);
  arma::mat fit_old(T, N, arma::fill::ones);
  arma::mat e(T, N, arma::fill::zeros); // residual
  arma::mat U(T, N, arma::fill::zeros);

  arma::mat alpha(N, 1, arma::fill::zeros);
  arma::mat xi(T, 1, arma::fill::zeros);

  arma::mat F(T, r, arma::fill::zeros);
  arma::mat L(N, r, arma::fill::zeros);

  arma::mat YY = Y;
  const double noise = 1e-12 * arma::norm(Y, "fro");
  // (in mc the fit is what the low-rank part adds, see take_out(), and that can be nothing)
  const double plus = mc == 1 ? 0.01 * arma::norm(Y, "fro") : 1e-10;
  List pf;
  List ife_inner;

  // Warm-start init: if fit_init is provided and shape matches, seed
  // the EM with it; otherwise fall back to fit = Y0 (cold-start).
  arma::mat warm_init = Y0;
  bool given = false;
  if (fit_init.isNotNull()) {
    arma::mat fi = Rcpp::as<arma::mat>(fit_init);
    if (fi.n_rows == static_cast<arma::uword>(T) &&
        fi.n_cols == static_cast<arma::uword>(N)) {
      warm_init = fi;
      given = true;
    }
  }

  // initial value for ife
  fit = warm_init;
  fit_old = fit;
  int stop_burnin = 0;
  // A constant and factors without unit and period effects: from a cold start, the loop first
  // takes out the mean, and from that solution it fits the constant and the factors together
  // (see factor_constant()). Both at once from the start can end in a worse solution when the
  // model has more factors than the data.
  ConstantStart start;
  start.mean_only = force == 0 && mc == 0 && r > 0 && !given;
  while (dif > tolerate && niter <= max_iter) {
    if (use_weight == 1) {
      YY = wE_adj(Y, fit, W, I); // e step: expectation
    } else {
      YY = E_adj(Y, fit, I);
    }
    if (mc == 0) {
      if (use_weight == 1 && stop_burnin == 0) {
        r_burnin = d - niter;
        r_burnin = std::max(r_burnin, r);
        ife_inner = ife_from(YY, force, 0, r_burnin, 0, 0, start);
      } else {
        ife_inner = ife_from(YY, force, 0, r, 0, 0, start);
      }
    } else {
      ife_inner = ife(YY, force, 1, 1, hard, lambda);
    }
    fit = as<arma::mat>(ife_inner["FE"]); // new overall fe

    // Component-wise convergence: max relative change across all components
    double dif_fit = 0.0;
    dif_fit = fit_change(fit, fit_old, W, use_weight, noise, plus);
    dif = dif_fit;
    // Check interactive FE convergence separately (may converge slower)
    if (r > 0 && mc == 0 && ife_inner.containsElementNamed("FE_inter_use")) {
      arma::mat FE_inter_new = as<arma::mat>(ife_inner["FE_inter_use"]);
      double norm_inter = arma::norm(FE_inter_use, "fro");
      if (norm_inter > 1e-10) {
        double dif_inter = arma::norm(FE_inter_new - FE_inter_use, "fro") /
                           norm_inter;
        if (dif_inter > dif) dif = dif_inter;
      }
      FE_inter_use = FE_inter_new;
    }

    fit_old = fit;
    niter = niter + 1;

    if (dif <= tolerate && niter <= d && use_weight == 1 && stop_burnin == 0 &&
        mc == 0) {
      stop_burnin = 1;
      dif = 1.0;
      niter = 0;
      fit = warm_init;  // post-burnin restart honors warm-start
      fit_old = fit;
    }
    if (start.mean_only && (dif <= tolerate || niter > max_iter)) {
      start = ConstantStart();
      stop_burnin = 1; // (the warm-up of weighted fits belongs to the first stage)
      dif = 1.0;
      niter = 0;
    }
  }
  e = FE_adj(Y - fit, I); // (YY is a weighted average of Y and the fit in weighted fits)
  FE_inter_use = as<arma::mat>(ife_inner["FE_inter_use"]);
  if (arma::accu(abs(FE_inter_use)) < 1e-10) {
    validF = 0;
  }

  List result;
  mu = as<double>(ife_inner["mu"]);
  result["mu"] = mu;
  result["niter"] = niter;
  result["dif"] = dif; // relative change at the last round (compared with tol)
  result["max_iter"] = max_iter; // the round cap this loop applied
  result["fit"] = fit;
  result["e"] = e;
  result["validF"] = validF;

  if (force == 1 || force == 3) {
    alpha = as<arma::mat>(ife_inner["alpha"]);
    result["alpha"] = alpha;
  }
  if (force == 2 || force == 3) {
    xi = as<arma::mat>(ife_inner["xi"]);
    result["xi"] = xi;
  }
  if (mc == 0) {
    result["lambda"] = as<arma::mat>(ife_inner["lambda"]);
    result["factor"] = as<arma::mat>(ife_inner["factor"]);
    result["VNT"] = as<arma::mat>(ife_inner["VNT"]);
  }
  if (use_weight == 1 && mc == 0) {
    result["burn_in"] = abs(1 - stop_burnin);
  }
  return (result);
}

/* Obtain additive fe for ub data; assume r>0 p>0
 *
 * fit_init: optional warm-start matrix (TT x N). See fe_ad_inter_iter
 * docstring. Same semantics: NULL = cold-start, non-null = seed EM
 * from a prior prediction surface.
 */
// [[Rcpp::export]]
List fe_ad_inter_covar_iter(const arma::cube& XX, const arma::mat& xxinv, const arma::mat& Y,
                            const arma::mat& Y0, const arma::mat& I, const arma::mat& W,
                            const arma::mat& beta0, int force,
                            int mc, // whether pca or mc method
                            int r, int hard, double lambda, double tolerate,
                            int max_iter = 1000,
                            Rcpp::Nullable<Rcpp::NumericMatrix> fit_init = R_NilValue) {
  int T = Y.n_rows;
  int N = Y.n_cols;
  int p = XX.n_slices;
  double dif = 1.0;
  int niter = 0;
  int validF = 1;
  int use_weight;
  int r_burnin;
  int d;
  if (T <= N) {
    d = T;
  } else {
    d = N;
  }

  if (Y.n_rows == W.n_rows && Y.n_cols == W.n_cols) {
    use_weight = 1;
  } else {
    use_weight = 0;
  }

  arma::mat beta(p, 1, arma::fill::zeros);
  if (p >= 0 && beta0.n_rows == static_cast<arma::uword>(p)) {
    beta = beta0;
  }
  double mu = 0;
  arma::mat VNT(r, r);
  arma::mat FE_inter_use(T, N, arma::fill::zeros); // ife
  arma::mat fit(T, N, arma::fill::zeros);
  arma::mat fit_old(T, N, arma::fill::ones);
  arma::mat U(T, N, arma::fill::zeros);
  arma::mat alpha(N, 1, arma::fill::zeros);
  arma::mat xi(T, 1, arma::fill::zeros);
  arma::mat YY = Y;
  const double noise = 1e-12 * arma::norm(Y, "fro");
  // (in mc the fit is what the low-rank part adds, see take_out(), and that can be nothing)
  const double plus = mc == 1 ? 0.01 * arma::norm(Y, "fro") : 1e-10;
  arma::mat e(T, N, arma::fill::zeros); // residual

  List ife_inner;
  List pf;
  arma::mat F;
  arma::mat L;
  // arma::mat fit_FE_inter_use_old(T, N, arma::fill::ones);
  // arma::mat fit_FE_inter_use(T, N, arma::fill::zeros);
  // double dif_FE_inter_use = 1.0;
  // initial value for ife

  // Warm-start init: if fit_init is provided and shape matches, seed
  // the EM with it; otherwise fall back to fit = Y0 (cold-start).
  arma::mat warm_init = Y0;
  bool given = false;
  if (fit_init.isNotNull()) {
    arma::mat fi = Rcpp::as<arma::mat>(fit_init);
    if (fi.n_rows == static_cast<arma::uword>(T) &&
        fi.n_cols == static_cast<arma::uword>(N)) {
      warm_init = fi;
      given = true;
    }
  }

  // if (hard == 0) {
  //   U = FE_adj(Y - Y0, I) ;
  //   if (mc == 0) {
  //     pf = panel_factor(U, r)  ;
  //     F = as<arma::mat>(pf["factor"]) ;
  //     L = as<arma::mat>(pf["lambda"]) ;
  //     FE_inter_use = F * L.t() ; // interactive fe
  //   }
  //   else {
  //     FE_inter_use = panel_FE(U, lambda, hard) ;
  //   }
  //   fit = Y0 + FE_inter_use ;
  //   fit_old = fit ;
  // } else {
  fit = warm_init;
  fit_old = fit;
  //}

  arma::mat covar_fit(T, N, arma::fill::zeros);
  for (int i = 0; i < p; i++) {
    covar_fit = covar_fit + XX.slice(i) * beta(i);
  }
  arma::mat FE = fit - covar_fit;

  int stop_burnin = 0;
  // A constant and factors without unit and period effects: from a cold start, the loop first
  // takes out the mean, and from that solution it fits the constant and the factors together
  // (see factor_constant()). Both at once from the start can end in a worse solution when the
  // model has more factors than the data.
  ConstantStart start;
  start.mean_only = force == 0 && mc == 0 && r > 0 && !given;
  // while ((dif > tolerate || dif_FE_inter_use > tolerate )&& niter <= max_iter) {
  while (dif > tolerate && niter <= max_iter) {

    YY = E_adj(Y, fit, I); // e-step: expectation

    // m1: estimate beta
    if (use_weight == 1) {
      beta = wpanel_beta(XX, xxinv, W, YY, FE); //  xxinv is xwxinv
    } else {
      beta = panel_beta(XX, xxinv, YY, FE);
    }

    covar_fit.zeros();
    for (int i = 0; i < p; i++) {
      covar_fit = covar_fit + XX.slice(i) * beta(i);
    }

    // m2: estimate interactive fe, additive fe, and mu
    if (use_weight == 1) {
      U = wE_adj(YY - covar_fit, FE, W, I); // e step: expeactation
    } else {
      U = E_adj(YY - covar_fit, FE, I);
    }

    if (use_weight == 1 && stop_burnin == 0) {
      r_burnin = d - niter;
      r_burnin = std::max(r_burnin, r);
      ife_inner = ife_from(U, force, mc, r_burnin, hard, lambda, start);
    } else {
      ife_inner = ife_from(U, force, mc, r, hard, lambda, start);
    }

    FE = as<arma::mat>(ife_inner["FE"]);
    fit = covar_fit + FE; // overall fe

    // Component-wise convergence
    double dif_fit = 0.0;
    dif_fit = fit_change(fit, fit_old, W, use_weight, noise, plus);
    dif = dif_fit;
    // Check interactive FE convergence separately
    if (r > 0 && mc == 0 && ife_inner.containsElementNamed("FE_inter_use")) {
      arma::mat FE_inter_new = as<arma::mat>(ife_inner["FE_inter_use"]);
      double norm_inter = arma::norm(FE_inter_use, "fro");
      if (norm_inter > 1e-10) {
        double dif_inter = arma::norm(FE_inter_new - FE_inter_use, "fro") /
                           norm_inter;
        if (dif_inter > dif) dif = dif_inter;
      }
      FE_inter_use = FE_inter_new;
    }
    // dif_FE_inter_use = arma::norm(fit_FE_inter_use - fit_FE_inter_use_old, "fro") / arma::norm(fit_FE_inter_use_old, "fro");
    // fit_FE_inter_use_old = fit_FE_inter_use;
    fit_old = fit;
    niter = niter + 1;

    if (dif <= tolerate && niter <= d && use_weight == 1 && stop_burnin == 0 &&
        mc == 0) {
      stop_burnin = 1;
      dif = 1.0;
      niter = 0;
      fit = warm_init;  // post-burnin restart honors warm-start
      fit_old = fit;
    }
    if (start.mean_only && (dif <= tolerate || niter > max_iter)) {
      start = ConstantStart();
      stop_burnin = 1; // (the warm-up of weighted fits belongs to the first stage)
      dif = 1.0;
      niter = 0;
    }
  }
  e = FE_adj(Y - fit, I);

  FE_inter_use = as<arma::mat>(ife_inner["FE_inter_use"]);
  if (arma::accu(abs(FE_inter_use)) < 1e-10) {
    validF = 0;
  }
  List result;
  mu = as<double>(ife_inner["mu"]);
  result["mu"] = mu;
  result["niter"] = niter;
  result["dif"] = dif; // relative change at the last round (compared with tol)
  result["max_iter"] = max_iter; // the round cap this loop applied
  result["e"] = e;
  result["beta"] = beta;
  result["fit"] = fit;
  result["validF"] = validF;

  if (force == 1 || force == 3) {
    alpha = as<arma::mat>(ife_inner["alpha"]);
    result["alpha"] = alpha;
  }
  if (force == 2 || force == 3) {
    xi = as<arma::mat>(ife_inner["xi"]);
    result["xi"] = xi;
  }
  if (mc == 0) {
    L = as<arma::mat>(ife_inner["lambda"]);
    F = as<arma::mat>(ife_inner["factor"]);
    VNT = as<arma::mat>(ife_inner["VNT"]);
    result["lambda"] = L;
    result["factor"] = F;
    result["VNT"] = VNT;
  }
  if (use_weight == 1 && mc == 0) {
    result["burn_in"] = abs(1 - stop_burnin);
  }
  return (result);
}

/* Main iteration for beta. It stops when a round changes the covariates' part of the
 * fit by less than a tenth of `tolerate` times the size of the residuals, so that neither the
 * covariates' unit of measurement nor the outcome's matters (or by no more than the
 * outcome's rounding error). With `constant` the model has a constant that is fitted
 * together with the factors (see factor_constant()); it is returned as `mu`. */
// [[Rcpp::export]]
List beta_iter(const arma::cube& X, const arma::mat& xxinv, const arma::mat& Y, int r,
               double tolerate, const arma::mat& beta0, int max_iter, bool constant = false) {

  /* beta: computed beta under iteration
   factor: estimated factor
   lambda: estimated loadings
   V: the eigenvalues matrix
   e: estimated residuals
   niter: number of interations to achieve convergence */
  int T = Y.n_rows;
  int N = Y.n_cols;
  int p = X.n_slices;
  int b_r = beta0.n_rows;
  arma::mat beta(p, 1, arma::fill::zeros);
  if (b_r == p) {
    beta = beta0;
  } // beta should have the same dimension as X, if not it will be reset to 0
  const double noise = 1e-12 * arma::norm(Y, "fro");
  auto covariates = [&]() {
    arma::mat fit(T, N, arma::fill::zeros);
    for (int k = 0; k < p; k++) {
      fit += X.slice(k) * beta(k);
    }
    return fit;
  };

  /* starting value */
  arma::mat covar_old = covariates();
  arma::mat U = Y - covar_old;
  ConstantStart start;
  double mu = constant ? factor_constant(U, r, start) : 0;
  List pf = factors_with_constant(U, mu, r, start);
  arma::mat F = as<arma::mat>(pf["factor"]);
  arma::mat L = as<arma::mat>(pf["lambda"]);
  arma::mat FE = mu + F * L.t();
  arma::mat e = U - FE;

  /* Loop */
  int niter = 0;
  bool done = false;
  while (!done && (niter < max_iter)) {
    niter++;
    beta = panel_beta(X, xxinv, Y, FE);
    arma::mat covar = covariates();
    U = Y - covar;
    if (constant) {
      mu = factor_constant(U, r, start);
    }
    pf = factors_with_constant(U, mu, r, start);
    F = as<arma::mat>(pf["factor"]);
    L = as<arma::mat>(pf["lambda"]);
    FE = mu + F * L.t();
    e = U - FE;
    const double change = arma::norm(covar - covar_old, "fro");
    done = change <= std::max(0.1 * tolerate * arma::norm(e, "fro"), noise);
    covar_old = covar;
  }
  arma::mat VNT = as<arma::mat>(pf["VNT"]);

  /* Storage */
  List result;
  result["niter"] = niter;
  result["mu"] = mu;
  result["beta"] = beta;
  result["e"] = e;
  result["lambda"] = L;
  result["factor"] = F;
  result["VNT"] = VNT;
  return (result);
}
