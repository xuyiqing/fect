#ifndef __FECT_H__
#define __FECT_H__


// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include <cmath>
#include <random>
using namespace Rcpp ;

arma::mat crossprod (const arma::mat& x, const arma::mat& y);
arma::mat E_adj (const arma::mat& E, const arma::mat& FE, const arma::mat& I);
arma::mat wE_adj (const arma::mat& E, const arma::mat& FE, const arma::mat& W, const arma::mat& I);
arma::mat FE_adj (const arma::mat& FE, const arma::mat& I);
arma::mat FE_missing (const arma::mat& FE, const arma::mat& I);
arma::mat subr (const arma::mat& X, const arma::mat& ind);
arma::mat M_gen (const arma::mat& Y_fit, const arma::mat& Y);
arma::mat M_gen_ub (const arma::mat& Y_fit, const arma::mat& Y, const arma::mat& I);
double alpha_hat (const arma::mat& res, const arma::mat& v);
double S (double a, double b, double w);
double gamma_hat (const arma::mat& res, const arma::mat& V);
double gamma_hat_ub (const arma::mat& res, const arma::mat& V, const arma::mat& I);
arma::mat V (const arma::mat& Y, const arma::mat& Y_fit);
arma::mat V_ub (const arma::mat& Y, const arma::mat& Y_fit, const arma::mat& I);
double loglh(const arma::mat& Y_fit, const arma::mat& Y);
double loglh_ub(const arma::mat& Y_fit, const arma::mat& Y, const arma::mat& I);
arma::mat data_ub_adj(const arma::mat& I_data, const arma::mat& data);
arma::mat XXinv(const arma::cube& X);
arma::mat wXXinv(const arma::cube& X, const arma::mat& w); 
/* The means taken out of the covariates before a fit (see covar_center()). */
struct CovarMeans {
  arma::mat mu;     // p x 1
  arma::mat unit;   // N x p
  arma::mat period; // T x p
  arma::uvec gone;  // the cells with I = 0
  arma::mat shift;  // their covariates as given minus those used in the loop
};
CovarMeans covar_center(arma::cube& XX, const arma::mat& I, int force, const arma::mat& beta0, arma::mat& Y0, Rcpp::Nullable<Rcpp::NumericMatrix>& fit_init);
void covar_restore(const CovarMeans& m, const arma::mat& beta, int force, double& mu, arma::mat& alpha, arma::mat& xi, arma::mat& fit);
List connected_levels(const LogicalMatrix& use, const IntegerMatrix& level, int n);
double fit_change(const arma::mat& now, const arma::mat& old, const arma::mat& W, int use_weight, double noise, double plus = 0);
double fit_change_rest(const arma::mat& now, const arma::mat& old, const arma::mat& Y, const arma::mat& I, const arma::mat& W, int use_weight, double noise);
double center_outcome(arma::mat& YY, arma::mat& Y0, const arma::mat& I, Rcpp::Nullable<Rcpp::NumericMatrix>& fit_init);
void take_out(const List& none, const arma::mat& I, arma::mat& YY, arma::mat& Y0, Rcpp::Nullable<Rcpp::NumericMatrix>& fit_init);
void put_back(const List& none, List& model);
arma::mat panel_beta(const arma::cube& X, const arma::mat& xxinv, const arma::mat& Y, const arma::mat& FE);
arma::mat wpanel_beta (const arma::cube& X, const arma::mat& xwxinv, const arma::mat& w, const arma::mat& Y, const arma::mat& FE);
List Y_demean(const arma::mat& Y, int force);
List Y_wdemean(const arma::mat& Y, const arma::mat& W, int force);
List fe_add(const arma::mat& alpha_Y, const arma::mat& xi_Y, double mu_Y, int T, int N, int force);
arma::mat panel_est(const arma::cube& X, const arma::mat& Y, const arma::mat& MF);
void svd_checked(arma::mat& U, arma::vec& s, arma::mat& V, const arma::mat& X);
List panel_factor(const arma::mat& E, int r);
arma::mat panel_FE(const arma::mat& E, double lambda, int hard);
List ife(const arma::mat& E, int force, int mc, int r, int hard, double lambda);
/* Where the search for the constant starts, see factor_constant(). */
struct ConstantStart {
  double angle = arma::datum::nan; // the constant as an angle; NaN: not known
  double bend = 0;                 // how fast the slope changed near it; 0: not known
  bool mean_only = false;          // no search: the constant is the mean of the matrix
};
List ife_from(const arma::mat& E, int force, int mc, int r, int hard, double lambda, ConstantStart& start);
double factor_constant(const arma::mat& E, int r, ConstantStart& start);
List factors_with_constant(const arma::mat& E, double constant, int r, const ConstantStart& start);
List fe_ad_iter(const arma::mat& Y, const arma::mat& Y0, const arma::mat& I, const arma::mat& W, int force, double tolerate, int max_iter);
List fe_ad_covar_iter(const arma::cube& XX, const arma::mat& xxinv, const arma::mat& Y, const arma::mat& Y0, const arma::mat& I, const arma::mat& beta0, const arma::mat& W, int force, double tolerate, int max_iter);
List fe_ad_inter_iter(const arma::mat& Y, const arma::mat& Y0, const arma::mat& I, const arma::mat& W, int force, int mc, int r, int hard, double lambda, double tolerate, int max_iter, Rcpp::Nullable<Rcpp::NumericMatrix> fit_init);
List fe_ad_inter_covar_iter(const arma::cube& XX, const arma::mat& xxinv, const arma::mat& Y, const arma::mat& Y0, const arma::mat& I, const arma::mat& W, const arma::mat& beta0, int force, int mc, int r, int hard, double lambda, double tolerate, int max_iter, Rcpp::Nullable<Rcpp::NumericMatrix> fit_init);
List beta_iter(const arma::cube& X, const arma::mat& xxinv, const arma::mat& Y, int r, double tolerate, const arma::mat& beta0, int max_iter, bool constant);
List qr_factor(const arma::mat& F, const arma::mat& L);
arma::mat IND(const arma::mat& I);
List subfe(const arma::mat& Y, const arma::mat& X, const arma::mat& I, int intercept);
List l_ub(const arma::mat& Y, const arma::mat& F, const arma::mat& I, int r, int force);
List f_ub(const arma::mat& Y, const arma::mat& L, const arma::mat& I, int r, int force);
List fe(const arma::mat& E, const arma::mat& F_old, const arma::mat& xi_old, int force, int r);
List fe_ub(const arma::mat& E, const arma::mat& I, const arma::mat& F_old, const arma::mat& xi_old, int force, int r);
List inter_fe(const arma::mat& Y, const arma::cube& X, int r, int force, const arma::mat& beta0, double tol, int max_iter);
List inter_fe_ub(const arma::mat& Y, const arma::mat& Y0, const arma::cube& X, const arma::mat& I, const arma::mat& W, const arma::mat& beta0, int r, int force, double tol, int max_iter, Rcpp::Nullable<Rcpp::NumericMatrix> fit_init);
List inter_fe_mc(const arma::mat& Y, const arma::mat& Y0, const arma::cube& X, const arma::mat& I, const arma::mat& W, const arma::mat& beta0, int r, double lambda, int force, double tol, int max_iter, Rcpp::Nullable<Rcpp::NumericMatrix> fit_init);
List inter_fe_d(const arma::mat& Y, const arma::mat& Y_fit0, const arma::mat& FE0, const arma::cube& X, int r, int force, int mniter, double w, double tol);
List inter_fe_d_ub(const arma::mat& Y, const arma::mat& Y_fit0, const arma::mat& FE0, const arma::cube& X, const arma::mat& I, int r, int force, int mniter, double w, double tol);
List inter_fe_d_qr(const arma::mat& Y, const arma::mat& Y_fit0, const arma::mat& FE0, const arma::mat& factor0, const arma::mat& xi0, const arma::cube& X, int r, int force, int mniter, double w, double tol);
List inter_fe_d_qr_ub(const arma::mat& Y, const arma::mat& Y_fit0, const arma::mat& FE0, const arma::mat& factor0, const arma::mat& xi0, const arma::cube& X, const arma::mat& I, int r, int force, int mniter, double w, double tol);
arma::mat cfe_unit_level(const arma::cube& X, const char* name);
arma::mat cfe_period_level(const arma::cube& X, const char* name);
List cfe_iter(const arma::cube& XX, const arma::mat& xxinv, const arma::cube& X_extra_FE, const arma::mat& Z, const arma::mat& Q, const arma::mat& gamma_labels, const arma::mat& kappa_labels, Rcpp::List Zgamma_id, Rcpp::List kappaQ_id, const arma::mat& Y, const arma::mat& Y0, const arma::mat& I, const arma::mat& W, const arma::mat& beta0, int force, int r, double tolerate, int max_iter, Rcpp::Nullable<Rcpp::NumericMatrix> fit_init);
List complex_fe_ub(const arma::mat& Y, const arma::mat& Y0, const arma::cube& X_covariates, const arma::cube& X_extra_FE, const arma::cube& X_Z, const arma::cube& X_Q, const arma::cube& X_gamma, const arma::cube& X_kappa, Rcpp::List Zgamma_id, Rcpp::List kappaQ_id, const arma::mat& I, const arma::mat& W, const arma::mat& beta0, int r, int force, double tol, int max_iter, Rcpp::Nullable<Rcpp::NumericMatrix> fit_init);
#endif
