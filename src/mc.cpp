#include "fect.h"

// matrix completion

/* Interactive Fixed Effects: matrix completion
 *
 * fit_init: optional warm-start matrix (TT x N) forwarded to the
 * inner EM via fe_ad_inter_iter. NULL (default) preserves the
 * pre-2.4.2 cold-start behavior. See inter_fe_ub doc for the
 * rationale.
 */
// [[Rcpp::export]]
List inter_fe_mc(
    const arma::mat& Y, const arma::mat& Y0, const arma::cube& X, const arma::mat& I, const arma::mat& W_in,
    const arma::mat& beta0,
    int r, // r > 0, the outcome has a factor-type fixed effect; r = 0 else
    double lambda, int force, double tol = 1e-5, int max_iter = 1000,
    Rcpp::Nullable<Rcpp::NumericMatrix> fit_init = R_NilValue) {
  
  arma::mat W = W_in;
  /* Dimensions */
  int T = Y.n_rows;
  int N = Y.n_cols;
  int p = X.n_slices;
  double obs = arma::accu(I);
  int niter = 0;
  int validF = 1;
  arma::mat beta;
  arma::mat U;
  double mu = 0;
  double mu_Y = 0;
  int use_weight;
  arma::mat WI;

  if (Y.n_rows == W.n_rows && Y.n_cols == W.n_cols) {
    use_weight = 1;
    W = W / W.max();
    WI = W % I;
  } else {
    use_weight = 0;
  }

  arma::mat alpha(N, 1, arma::fill::zeros);
  arma::mat xi(T, 1, arma::fill::zeros);
  arma::mat fit(T, N, arma::fill::zeros);
  // double sigma2 = 0;

  arma::mat invXX;

  /* duplicate data */
  arma::mat YY = Y;
  arma::cube XX = X;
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
    if (force == 0 && r == 0) { // no covariate and force == 0 and r == 0
      if (use_weight == 1) {
        mu_Y = accu(YY % WI) / accu(WI);
        mu = mu_Y;
        YY = FE_adj(YY - mu_Y, I);
      } else {
        mu_Y = accu(YY) / obs;
        mu = mu_Y;
        YY = FE_adj(YY - mu_Y, I);
      }
    }
  }

  const CovarMeans means = covar_center(XX, I, force, beta0, Y0_use, fit_init);

  /* Main Algorithm */
  if (p1 == 0) {
    if (r > 0) {
      // add fe ; inter fe ; iteration

      // soft impute as starting value
      List none; // the model without the low-rank part (see take_out())
      if (force > 0) {
        none = fe_ad_iter(YY, Y0_use, I, W, force, std::min(tol, 1e-5), max_iter);
        take_out(none, I, YY, Y0_use, fit_init);
      }
      List fe_ad_inter =
          fe_ad_inter_iter(YY, Y0_use, I, W, force, 1, 1, 0, lambda, tol, max_iter, fit_init);
      if (force > 0) {
        put_back(none, fe_ad_inter);
      }

      // fit = as<arma::mat>(fe_ad_inter["fit"]) ;
      // hard impute
      // fe_ad_inter = fe_ad_inter_iter(YY, fit, I, force, 1, 1, 1, lambda, tol)
      // ;

      fit = as<arma::mat>(fe_ad_inter["fit"]);
      mu = as<double>(fe_ad_inter["mu"]);
      U = as<arma::mat>(fe_ad_inter["e"]);
      if (force == 1 || force == 3) {
        alpha = as<arma::mat>(fe_ad_inter["alpha"]);
      }
      if (force == 2 || force == 3) {
        xi = as<arma::mat>(fe_ad_inter["xi"]);
      }
      niter = as<int>(fe_ad_inter["niter"]);
      validF = as<int>(fe_ad_inter["validF"]);
    } else {
      if (force == 0) {
        U = YY;
        fit.fill(mu);
        validF = 0;
      } else {
        // add fe; iteration
        List fe_ad = fe_ad_iter(YY, Y0_use, I, W, force, tol, max_iter);
        mu = as<double>(fe_ad["mu"]);
        U = as<arma::mat>(fe_ad["e"]);
        fit = as<arma::mat>(fe_ad["fit"]);
        if (force == 1 || force == 3) {
          alpha = as<arma::mat>(fe_ad["alpha"]);
        }
        if (force == 2 || force == 3) {
          xi = as<arma::mat>(fe_ad["xi"]);
        }
        niter = as<int>(fe_ad["niter"]);
        validF = 0;
      }
    }
  } else {
    /* starting value:  the OLS estimator */
    if (use_weight == 1) {
      invXX = wXXinv(XX, W);
    } else {
      invXX = XXinv(XX); // compute (X'X)^{-1}, outside beta iteration
    }
    if (r == 0) {
      // add fe, covar; iteration
      List fe_ad = fe_ad_covar_iter(XX, invXX, YY, Y0_use, I, beta0, W, force, tol,
                                    max_iter);
      mu = as<double>(fe_ad["mu"]);
      beta = as<arma::mat>(fe_ad["beta"]);
      U = as<arma::mat>(fe_ad["e"]);
      fit = as<arma::mat>(fe_ad["fit"]);
      if (force == 1 || force == 3) {
        alpha = as<arma::mat>(fe_ad["alpha"]);
      }
      if (force == 2 || force == 3) {
        xi = as<arma::mat>(fe_ad["xi"]);
      }
      niter = as<int>(fe_ad["niter"]);
      validF = 0;
    } else if (r > 0) {
      // add, covar, interactive, iteration
      // soft impute as starting value
      const List none = fe_ad_covar_iter(XX, invXX, YY, Y0_use, I, beta0, W, force,
                                         std::min(tol, 1e-5), max_iter);
      take_out(none, I, YY, Y0_use, fit_init);
      List fe_ad_inter_covar =
          fe_ad_inter_covar_iter(XX, invXX, YY, Y0_use, I, W, arma::mat(p1, 1, arma::fill::zeros),
                                 force, 1, 1, 0, lambda, tol, max_iter, fit_init);
      put_back(none, fe_ad_inter_covar);
      beta = as<arma::mat>(fe_ad_inter_covar["beta"]);
      fit = as<arma::mat>(fe_ad_inter_covar["fit"]);

      // hard impute
      // fe_ad_inter_covar = fe_ad_inter_covar_iter(XX, invXX,
      //           YY, fit, I, beta,
      //           force, 1, 1, 1, lambda, tol) ;

      // beta = as<arma::mat>(fe_ad_inter_covar["beta"]) ;
      // fit = as<arma::mat>(fe_ad_inter_covar["fit"]) ;
      mu = as<double>(fe_ad_inter_covar["mu"]);
      U = as<arma::mat>(fe_ad_inter_covar["e"]);
      if (force == 1 || force == 3) {
        alpha = as<arma::mat>(fe_ad_inter_covar["alpha"]);
      }
      if (force == 2 || force == 3) {
        xi = as<arma::mat>(fe_ad_inter_covar["xi"]);
      }
      niter = as<int>(fe_ad_inter_covar["niter"]);
      validF = as<int>(fe_ad_inter_covar["validF"]);
    }
  }

  covar_restore(means, beta, force, mu, alpha, xi, fit);
  mu += mean_Y;
  fit += mean_Y;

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
  output["validF"] = validF;

  // if ( !(force == 0 && r == 0 && p1 == 0) ) {
  output["niter"] = niter;
  // }
  if (force == 1 || force == 3) {
    output["alpha"] = alpha;
  }
  if (force == 2 || force == 3) {
    output["xi"] = xi;
  }
  output["residuals"] = U;
  output["validX"] = validX;
  return (output);
}
