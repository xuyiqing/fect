#include "fect.h"

// auxiliary functions


/* cross product */
arma::mat crossprod (const arma::mat& x, const arma::mat& y) {
  return(x.t() * y);
}

/* Expectation :E if Iij==0, Eij=FEij */
arma::mat E_adj (const arma::mat& E, const arma::mat& FE,
                 const arma::mat& I) {
  int T = E.n_rows ;
  int N = E.n_cols ;
  arma::mat EE = E ;
  for (int i = 0; i < T; i++) {
    for (int j = 0; j < N; j++) {
      if (I(i, j) == 0) {
        EE(i, j) = FE(i, j) ;
      }
    }
  }
  return(EE) ;
}

/* Expectation Step :E if Iij==0, Eij=FEij with Weights */
// [[Rcpp::export]]
arma::mat wE_adj (const arma::mat& E, const arma::mat& FE, const arma::mat& W,
                  const arma::mat& I) {
  int T = E.n_rows ;
  int N = E.n_cols ;
  arma::mat EE = E ;
  for (int i = 0; i < T; i++) {
    for (int j = 0; j < N; j++) {
      if (I(i, j) == 0) {
        EE(i, j) = FE(i, j) ;
      }
      else{
        EE(i, j) = (1-W(i,j))*FE(i, j) + W(i,j)*E(i, j) ;
      }
    }
  }
  return(EE) ;
}


/* reset FEij=0 if Iij==0 */
arma::mat FE_adj (const arma::mat& FE, const arma::mat& I) {
  int T = FE.n_rows ;
  int N = FE.n_cols ;
  arma::mat FEE = FE ;
  for (int i = 0; i < T; i++) {
    for (int j = 0; j < N; j++) {
      if (I(i, j) == 0) {
        FEE(i, j) = 0 ;
      }
    }
  }
  return(FEE) ;
}

/* drop values if Iij == 1 */
arma::mat FE_missing (const arma::mat& FE, const arma::mat& I) {
  int T = FE.n_rows ;
  int N = FE.n_cols ;
  arma::mat FEE = FE ;
  for (int i = 0; i < T; i++) {
    for (int j = 0; j < N; j++) {
      if (I(i, j) == 1) {
        FEE(i, j) = 0 ;
      }
    }
  }
  return(FEE) ;
}
        /* ------------------------------------------ */
/* ------------------- 2. Only for Probit ----------------------- */
        /* ------------------------------------------ */

arma::mat subr (const arma::mat& X, const arma::mat& ind) {
  int N = X.n_cols ;
  int t = ind.n_rows ;
  arma::mat subX(t, N, arma::fill::zeros) ;

  for (int i = 0; i < t; i++) {
    subX.row(i) = X.row(ind(i,0)) ;
  }
  return(subX) ;
}

/* compute M in the EM algorithm for probit model */
arma::mat M_gen (const arma::mat& Y_fit, const arma::mat& Y) {
  int T = Y.n_rows;
  int N = Y.n_cols;
  arma::mat M(T, N, arma::fill::zeros);
  for(int i=0; i<T; i++) {
    for(int j=0; j<N; j++) {
      if(Y(i,j)==1){
        M(i,j)=R::dnorm(-Y_fit(i,j),0.0,1.0,false)
        /(1-R::pnorm(-Y_fit(i,j),0.0,1.0,true,false));
      }
      else if(Y(i,j)==0){
        M(i,j)=-R::dnorm(-Y_fit(i,j),0.0,1.0,false)
        /R::pnorm(-Y_fit(i,j),0.0,1.0,true,false);
      }
    }
  }
  return(M);
}

/* compute M in the EM algorithm for probit model for ub data */
arma::mat M_gen_ub (const arma::mat& Y_fit, const arma::mat& Y, const arma::mat& I) {
  int T = Y.n_rows;
  int N = Y.n_cols;
  arma::mat M(T, N, arma::fill::zeros);
  for(int i=0; i<T; i++) {
    for(int j=0; j<N; j++) {
      if(I(i,j)!=0){
        if(Y(i,j)==1){
          M(i,j)=R::dnorm(-Y_fit(i,j),0.0,1.0,false)
          /(1-R::pnorm(-Y_fit(i,j),0.0,1.0,true,false));
        }
        else if(Y(i,j)==0){
          M(i,j)=-R::dnorm(-Y_fit(i,j),0.0,1.0,false)
          /R::pnorm(-Y_fit(i,j),0.0,1.0,true,false);
        }
      }  
    }
  }
  return(M);
}

/* calculate alpha in px */
double alpha_hat (const arma::mat& res, const arma::mat& v) {
  int T = res.n_rows;
  int N = res.n_cols;
  arma::mat vhat(T, N, arma::fill::zeros);
  for (int i = 0; i < T; i++) {
    for (int j = 0; j < N; j++) {
      vhat(i,j) = pow(res(i,j),2) + v(i,j);
    }
  }
  double alhat2 = arma::accu(vhat)/(N*T);
  double alhat = sqrt(alhat2);
  return(alhat);
}

/* calculate S in mopx */
double S (double a, double b, double w) {
  double out;
  if(b>=a){
    out = (1+w)*b-w*a;
  }
  else{
    out = pow(b,(1+w))*pow(a,(-w));
  }
  return(out);
}

/* calculate gamma_hat in mopx */
double gamma_hat (const arma::mat& res, const arma::mat& V) {
  int T = res.n_rows;
  int N = res.n_cols;
  arma::mat gam(T,N, arma::fill::zeros);
  double out;
  for(int i=0; i<T; i++){
    for(int j=0; j<N; j++){
      gam(i,j)=pow(res(i,j),2)+V(i,j);
    }
  }
  out = (N*T)/arma::accu(gam);
  return(out);
}

/* calculate gamma_hat in mopx; unbalanced */
double gamma_hat_ub (const arma::mat& res, const arma::mat& V, const arma::mat& I) {
  int T = res.n_rows;
  int N = res.n_cols;
  arma::mat gam(T, N, arma::fill::zeros);
  double out;
  for(int i=0; i<T; i++){
    for(int j=0; j<N; j++){
      if(I(i,j)==1){
        gam(i,j)=pow(res(i,j),2)+V(i,j);
      }
    }
  }
  out = arma::accu(I)/arma::accu(gam);
  return(out);
}


/* calculate v in px */
arma::mat V (const arma::mat& Y, const arma::mat& Y_fit) {
  int T = Y.n_rows ;
  int N = Y.n_cols ;
  arma::mat Vij(T, N, arma::fill::zeros) ;
  for(int i=0; i<T; i++){
    for(int j=0; j<N; j++){
      if(Y(i,j)==1){
        Vij(i,j)=1-(Y_fit(i,j)+R::dnorm(Y_fit(i,j),0.0,1.0,false)
          /R::pnorm(Y_fit(i,j),0.0,1.0,true,false))*
            (R::dnorm(Y_fit(i,j),0.0,1.0,false)/
             R::pnorm(Y_fit(i,j),0.0,1.0,true,false)) ;
      }
      else if(Y(i,j)==0){
        Vij(i,j)=1-(-Y_fit(i,j)+R::dnorm(Y_fit(i,j),0.0,1.0,false)
          /R::pnorm(-Y_fit(i,j),0.0,1.0,true,false))*
            (R::dnorm(Y_fit(i,j),0.0,1.0,false)/
             R::pnorm(-Y_fit(i,j),0.0,1.0,true,false)) ;
      }
    }
  }
  return(Vij) ;
}

/* calculate v in px; unbalanced */
arma::mat V_ub (const arma::mat& Y, const arma::mat& Y_fit, const arma::mat& I) {
  int T = Y.n_rows ;
  int N = Y.n_cols ;
  arma::mat Vij(T, N, arma::fill::ones) ;
  for(int i=0; i<T; i++){
    for(int j=0; j<N; j++){
      if(I(i,j)==1){
        if(Y(i,j)==1){
          Vij(i,j)=1-(Y_fit(i,j)+R::dnorm(Y_fit(i,j),0.0,1.0,false)
              /R::pnorm(Y_fit(i,j),0.0,1.0,true,false))*
              (R::dnorm(Y_fit(i,j),0.0,1.0,false)/
              R::pnorm(Y_fit(i,j),0.0,1.0,true,false)) ;
        }
        else if(Y(i,j)==0){
          Vij(i,j)=1-(-Y_fit(i,j)+R::dnorm(Y_fit(i,j),0.0,1.0,false)
            /R::pnorm(-Y_fit(i,j),0.0,1.0,true,false))*
              (R::dnorm(Y_fit(i,j),0.0,1.0,false)/
               R::pnorm(-Y_fit(i,j),0.0,1.0,true,false)) ;
        }
      }
    }
  }
  return(Vij) ;
}
        /* ------------------------------------------ */
/* ------------------ 3. Functions exported  ----------------------- */
        /* ------------------------------------------ */

/* probit: log likelihood: sum */
// [[Rcpp::export]]
double loglh (const arma::mat& Y_fit, const arma::mat& Y) {
  int T = Y.n_rows;
  int N = Y.n_cols;
  arma::mat lh(T, N, arma::fill::zeros);
  for(int i=0; i<T; i++){
    for(int j=0; j<N; j++){
      if(Y(i,j)==1){
        lh(i,j)=log(R::pnorm(Y_fit(i,j),0.0,1.0,true,false));
      }
      else if(Y(i,j)==0){
          lh(i,j)=log(1-R::pnorm(Y_fit(i,j),0.0,1.0,true,false));
      }
    }
  }
  double llh = arma::accu(lh);
  return(llh); 
}

/* probit: log likelihood: sum unbalanced case */
// [[Rcpp::export]]
double loglh_ub (const arma::mat& Y_fit, const arma::mat& Y, const arma::mat& I) {
  int T = Y.n_rows;
  int N = Y.n_cols;
  arma::mat lh(T, N, arma::fill::zeros);
  for(int i=0; i<T; i++){
    for(int j=0; j<N; j++){
      if(I(i,j)==1){
        if(Y(i,j)==1){
          lh(i,j)=log(R::pnorm(Y_fit(i,j),0.0,1.0,true,false));
        }
        else if(Y(i,j)==0){
          lh(i,j)=log(1-R::pnorm(Y_fit(i,j),0.0,1.0,true,false));
        }
      }
    }
  }
  double llh = arma::accu(lh);
  return(llh); 
} 

/* adjust unbalanced data */
// [[Rcpp::export]]
arma::mat data_ub_adj (const arma::mat& I_data, const arma::mat& data) {
  int count = I_data.n_rows ;
  //int total = data.n_rows ;
  int nov = data.n_cols ;
  arma::mat data_adj(count,nov) ;
  data_adj.fill(arma::datum::nan) ;
  int j = 0;
  for(int i=0; i<count; i++){
    if(I_data(i,0)==1){
      data_adj.row(i) = data.row(j);
      j++;
    }
  }
  return(data_adj);
}

/* Reciprocal condition number, computed on the column-scaled X'X, below
   which X'X is treated as singular. The test does not depend on the
   covariates' units: X'X is first scaled to unit diagonal,
   xs = D X'X D with D = diag(s), s_j = 1 / sqrt(X'X_jj) (the
   correlation-scaled X'X). If every covariate is non-zero and
   rcond(xs) > FECT_XX_RCOND_MIN, the (weighted) inverses below invert the
   unscaled X'X exactly as before (inv() / inv_sympd()), so a full-rank
   design keeps that path whatever the scale of its covariates. Otherwise
   (exact or near-exact collinearity, or an all-zero covariate, whose s_j
   is set to 1) they return D pinv(xs) D, a symmetric generalized inverse
   G of X'X (X'X G X'X = X'X, with a zero row and column for an all-zero
   covariate), instead of stopping with "inv(): matrix is singular".
   fect() drops exactly collinear covariates before fitting; this guards
   the cases it cannot see, e.g. a bootstrap replicate whose covariates
   happen to be collinear. */
static const double FECT_XX_RCOND_MIN = 1e-12;

/* Column scaling for the test above: fills s and xs = diag(s) xx diag(s)
   and returns true when xx is to be inverted as before (every diagonal
   entry positive and rcond(xs) > FECT_XX_RCOND_MIN). */
static bool xx_scaled_ok (const arma::mat& xx, arma::vec& s, arma::mat& xs) {
  arma::uword p = xx.n_rows ;
  s.set_size(p) ;
  bool all_pos = true ;
  for (arma::uword j = 0; j < p; j++) {
    if (xx(j, j) > 0) {
      s(j) = 1.0 / std::sqrt(xx(j, j)) ;
    }
    else {
      s(j) = 1.0 ;
      all_pos = false ;
    }
  }
  xs = arma::diagmat(s) * xx * arma::diagmat(s) ;
  if (!all_pos) {
    return(false) ;
  }
  double rc = arma::rcond(xs) ;
  return(std::isfinite(rc) && rc > FECT_XX_RCOND_MIN) ;
}

/* Three dimensional matrix inverse */
// [[Rcpp::export]]
arma::mat XXinv (const arma::cube& X) { 
  int p = X.n_slices ;
  arma::mat xx(p, p) ;
  for (int k = 0; k < p; k++) {
    for (int m = 0; m < p; m++) {
      if (k > m) {
        xx(k, m) = xx(m, k);
      }
      else {
        xx(k, m) = trace(crossprod(X.slice(k), X.slice(m))) ;
      }
    }
  } 
  /* non-finite entries: inverted as before */
  if (!xx.is_finite()) {
    return(inv(xx)) ;
  }
  arma::vec s ;
  arma::mat xs ;
  if (xx_scaled_ok(xx, s, xs)) {
    return(inv(xx)) ;
  }
  return(arma::diagmat(s) * arma::pinv(xs) * arma::diagmat(s)) ;
}

/* weighted inverse*/
/* X: T*N*p; W:T*N */
// [[Rcpp::export]]
arma::mat wXXinv (const arma::cube& X, const arma::mat& w) { 
  int p = X.n_slices ;
  arma::mat w_sr = pow(w,0.5) ;
  arma::mat xx(p, p) ;
  for (int k = 0; k < p; k++) {
    for (int m = 0; m < p; m++) {
      if (k > m) {
        xx(k, m) = xx(m, k);
      }
      else {
        xx(k, m) = trace(crossprod(w_sr%X.slice(k), w_sr%X.slice(m))) ;
      }
    }
  }  
  /* non-finite entries: inverted as before */
  if (!xx.is_finite()) {
    return(inv_sympd(xx)) ;
  }
  arma::vec s ;
  arma::mat xs ;
  if (xx_scaled_ok(xx, s, xs)) {
    return(inv_sympd(xx)) ;
  }
  return(arma::diagmat(s) * arma::pinv(xs) * arma::diagmat(s)) ;
}


/* The loops for incomplete panels estimate the coefficients of the covariates and
 * the fixed effects in turn. When a covariate has a large mean, or differs much
 * more between units than within them, each step mostly undoes the other: the
 * changes fall below `tol` long before the fit is right. (Before 2.5.4 this gave
 * wrong estimates without a message; inter_fe() always took the means out.)
 *
 * covar_center() takes out of each covariate its mean, which the constant of the
 * model absorbs, and the unit and period means that the fixed effects (force) can
 * absorb, so the model stays the same. A cell that is not used in the fit (I = 0: no row in the data, or
 * treated) has no say in the solution. While the loop runs it gets the covariate
 * that its unit and period suggest instead of its own value, which is 0 when the
 * data have no row; the starting values change with it. covar_restore() turns
 * the effects, and the fit at those cells, into those of the covariates as given.
 * A covariate that the fixed effects absorb altogether stays as it is. */
CovarMeans covar_center(arma::cube& XX, const arma::mat& I, int force,
                        const arma::mat& beta0, arma::mat& Y0,
                        Rcpp::Nullable<Rcpp::NumericMatrix>& fit_init) {
  const int T = XX.n_rows, N = XX.n_cols, p = XX.n_slices;
  const bool unit_fe = force == 1 || force == 3, period_fe = force == 2 || force == 3;
  CovarMeans m;
  m.mu.zeros(p, 1);
  m.unit.zeros(N, p);
  m.period.zeros(T, p);
  m.gone = arma::find(I == 0);
  m.shift.zeros(m.gone.n_elem, p);
  arma::vec n_unit = arma::sum(I, 0).t(), n_period = arma::sum(I, 1);
  n_unit.elem(arma::find(n_unit == 0)).ones();
  n_period.elem(arma::find(n_period == 0)).ones();
  for (int k = 0; k < p; k++) {
    arma::mat x = XX.slice(k);
    const double size = arma::abs(x).max();
    double mu = arma::accu(x % I) / arma::accu(I);
    arma::vec unit(N, arma::fill::zeros), period(T, arma::fill::zeros);
    x -= mu;
    if (m.gone.n_elem > 0) {
      arma::vec a(N, arma::fill::zeros), b(T, arma::fill::zeros);
      arma::mat left = x % I;
      for (int pass = 0; pass < 5; pass++) {
        arma::vec d = arma::sum(left, 0).t() / n_unit;
        a += d;
        left.each_row() -= d.t();
        left %= I;
        d = arma::sum(left, 1) / n_period;
        b += d;
        left.each_col() -= d;
        left %= I;
      }
      arma::mat fill(T, N);
      fill.each_col() = b;
      fill.each_row() += a.t();
      x.elem(m.gone) = fill.elem(m.gone);
    }
    arma::vec used = x.elem(m.gone);
    double rest = arma::accu(x) / (double(T) * N);
    x -= rest;
    if (unit_fe) {
      unit = arma::mean(x, 0).t();
      x.each_row() -= unit.t();
    }
    if (period_fe) {
      period = arma::mean(x, 1);
      x.each_col() -= period;
    }
    if (arma::abs(x).max() > 1e-12 * size) {
      arma::vec given = arma::mat(XX.slice(k)).elem(m.gone);
      m.shift.col(k) = given - (used + mu);
      XX.slice(k) = x;
      m.mu(k, 0) = mu + rest;
      m.unit.col(k) = unit;
      m.period.col(k) = period;
    }
  }
  if (m.gone.n_elem > 0 && p > 0 && beta0.n_rows == static_cast<arma::uword>(p)) {
    const arma::vec move = m.shift * beta0.col(0);
    Y0.elem(m.gone) -= move;
    if (fit_init.isNotNull()) {
      arma::mat fi = Rcpp::as<arma::mat>(fit_init);
      if (arma::size(fi) == arma::size(I)) {
        fi.elem(m.gone) -= move;
        fit_init = Rcpp::Nullable<Rcpp::NumericMatrix>(Rcpp::wrap(fi));
      }
    }
  }
  return m;
}

void covar_restore(const CovarMeans& m, const arma::mat& beta, int force,
                   double& mu, arma::mat& alpha, arma::mat& xi, arma::mat& fit) {
  if (m.mu.n_rows == 0) {
    return;
  }
  mu -= arma::accu(m.mu % beta);
  if (force == 1 || force == 3) {
    alpha -= m.unit * beta;
  }
  if (force == 2 || force == 3) {
    xi -= m.period * beta;
  }
  if (m.gone.n_elem > 0) {
    fit.elem(m.gone) += m.shift * beta.col(0);
  }
}

/* The loops stop when the fit changes little relative to its size, so a large
 * mean of the outcome stops them early. Takes the mean of the observed cells out
 * of the outcome and the starting values and returns it. */
double center_outcome(arma::mat& YY, arma::mat& Y0, const arma::mat& I,
                      Rcpp::Nullable<Rcpp::NumericMatrix>& fit_init) {
  const double m = arma::accu(YY % I) / arma::accu(I);
  YY -= m * I;
  Y0 -= m;
  if (arma::abs(YY).max() <= 1e-13 * std::abs(m)) { // the same outcome in every cell
    YY.zeros();
    Y0.zeros();
    fit_init = R_NilValue;
    return m;
  }
  if (fit_init.isNotNull()) {
    arma::mat fi = Rcpp::as<arma::mat>(fit_init);
    fi -= m;
    fit_init = Rcpp::Nullable<Rcpp::NumericMatrix>(Rcpp::wrap(fi));
  }
  return m;
}

/* A model with factors, or with a low-rank part, absorbs the fit of the same model
 * without them (`none`), so taking that fit out of the outcome first leaves the
 * solution the same. The loops need it: large effects that the starting values do
 * not contain are first taken for factors, and large effects of any kind hide the
 * changes of the low-rank part from the stopping rule. take_out() does this for the
 * outcome and the starting values, put_back() adds `none` to the result. */
void take_out(const List& none, const arma::mat& I, arma::mat& YY, arma::mat& Y0,
              Rcpp::Nullable<Rcpp::NumericMatrix>& fit_init) {
  const arma::mat fit = as<arma::mat>(none["fit"]);
  YY -= fit % I;
  Y0.zeros();
  if (fit_init.isNotNull()) {
    const arma::mat fi = Rcpp::as<arma::mat>(fit_init);
    if (fi.n_rows == fit.n_rows && fi.n_cols == fit.n_cols) {
      fit_init = Rcpp::Nullable<Rcpp::NumericMatrix>(Rcpp::wrap(arma::mat(fi - fit)));
    }
  }
}

void put_back(const List& none, List& model) {
  model["mu"] = as<double>(model["mu"]) + as<double>(none["mu"]);
  for (const char* part : {"beta", "fit", "alpha", "xi"}) {
    if (model.containsElementNamed(part) && none.containsElementNamed(part)) {
      model[part] = arma::mat(as<arma::mat>(model[part]) + as<arma::mat>(none[part]));
    }
  }
  for (const char* part : {"gamma", "kappa"}) {
    if (model.containsElementNamed(part)) {
      List both = model[part], add = none[part];
      for (int k = 0; k < both.size(); k++) {
        both[k] = arma::mat(as<arma::mat>(both[k]) + as<arma::mat>(add[k]));
      }
      model[part] = both;
    }
  }
}

/* The change of the fit in one round, relative to its size (plus `plus`). None when
 * it is at most `noise`, the rounding error of the outcome: a fit that is zero up
 * to rounding would never settle otherwise. */
double fit_change(const arma::mat& now, const arma::mat& old, const arma::mat& W,
                  int use_weight, double noise, double plus) {
  const double d = use_weight == 1 ? arma::norm(W % (now - old), "fro")
                                   : arma::norm(now - old, "fro");
  if (d <= noise) {
    return 0;
  }
  return d / ((use_weight == 1 ? arma::norm(W % old, "fro") : arma::norm(old, "fro")) + plus);
}

/* The same, relative to the residuals: large effects that the model absorbs make the
 * fit large, not the residuals. For models without factors. (The second term is for
 * outcomes that the model fits almost perfectly.) */
double fit_change_rest(const arma::mat& now, const arma::mat& old, const arma::mat& Y,
                       const arma::mat& I, const arma::mat& W, int use_weight,
                       double noise) {
  const arma::mat w = use_weight == 1 ? arma::mat(W % I) : I;
  const double d = use_weight == 1 ? arma::norm(W % (now - old), "fro")
                                   : arma::norm(now - old, "fro");
  if (d <= noise) {
    return 0;
  }
  return d / std::max(arma::norm(w % (Y - now), "fro"), 1e-5 * arma::norm(w % now, "fro"));
}

/* Obtain beta given interactive fe */
// [[Rcpp::export]]
arma::mat panel_beta (const arma::cube& X, const arma::mat& xxinv,
                      const arma::mat& Y, const arma::mat& FE) {
  int p = X.n_slices ; 
  arma::mat xy(p, 1, arma::fill::zeros) ;
  const arma::mat rest = Y - FE ;
  // the sum over cells is the trace of X'(Y - FE), without forming that N x N matrix
  for (int k = 0; k < p; k++) {
    xy(k) = arma::accu(X.slice(k) % rest) ;
  }
  return(xxinv * xy);
}

/* Obtain beta given interactive fe using weighted regression */
// [[Rcpp::export]]
arma::mat wpanel_beta (const arma::cube& X, const arma::mat& xwxinv, const arma::mat& w,
                       const arma::mat& Y, const arma::mat& FE) {
  int p = X.n_slices ; 
  arma::mat xwy(p, 1, arma::fill::zeros) ;
  const arma::mat rest = w % (Y - FE) ;
  for (int k = 0; k < p; k++) {
    xwy(k) = arma::accu(X.slice(k) % rest) ;
  }
  return(xwxinv * xwy);
}


/* Obtain OLS panel estimate */
// [[Rcpp::export]]
arma::mat panel_est (const arma::cube& X, const arma::mat& Y, const arma::mat& MF) {
  int p = X.n_slices ;
  arma::mat xx(p, p, arma::fill::zeros);
  arma::mat xy(p, 1, arma::fill::zeros);
  if (p==1) {
    xx(0,0) = trace(X.slice(0).t() * MF * X.slice(0)) ;
    xy(0,0) = trace(X.slice(0).t() * MF * Y) ;
  }
  if (p>1) {
    for (int k = 0; k < p; k++) {
      arma::mat MFX1 = MF * X.slice(k) ;
      xy(k, 0) = trace(crossprod(MFX1, Y)) ;
      for (int m = k; m < p; m++) {
        arma::mat MFX2 = MF * X.slice(m) ;
        xx(k, m) = trace(crossprod(MFX1, MFX2)) ;
        if (k < m) {
          xx(m, k) = xx(k, m) ;
        }
      }
    }
  }
  return(xx.i() * xy) ;
}

/* The sets of levels (periods, or the groups of an extra fixed effect) that the
 * cells of `use` connect: two levels are connected when a unit has a cell in
 * both, or through other units and levels. The effects of a unit and of a level
 * can be told apart only within a set. `level` is each cell's level, 1 to n, or
 * NA. Returns the set of each level (0: no cell) and, by unit, whether it joins
 * levels that the units before it leave apart: without the units that do not, the
 * sets stay as they are. */
// [[Rcpp::export]]
List connected_levels(const LogicalMatrix& use, const IntegerMatrix& level,
                      int n) {
  std::vector<int> root(n);
  for (int j = 0; j < n; j++) root[j] = j;
  auto find = [&root](int j) {
    while (root[j] != j) {
      root[j] = root[root[j]];
      j = root[j];
    }
    return j;
  };
  std::vector<bool> seen(n, false);
  LogicalVector joins(use.ncol());
  for (int i = 0; i < use.ncol(); i++) {
    int first = -1;
    for (int t = 0; t < use.nrow(); t++) {
      if (use(t, i) != 1 || level(t, i) < 1) continue; // NA is negative
      int j = level(t, i) - 1;
      seen[j] = true;
      if (first < 0) first = j;
      int a = find(first), b = find(j);
      if (a != b) {
        root[b] = a;
        joins[i] = true;
      }
    }
  }
  IntegerVector set(n);
  std::vector<int> number(n, 0);
  int k = 0;
  for (int j = 0; j < n; j++) {
    if (!seen[j]) continue;
    int a = find(j);
    if (number[a] == 0) number[a] = ++k;
    set[j] = number[a];
  }
  return List::create(Named("level") = set, Named("joins") = joins);
}

/* Which cells of a linear model's design do the cells of `use` determine? The
 * model is a sum of terms: term k adds value[k](cell, ) times the coefficients of
 * the cell's level in level[k] (1, 2, ...; NA: nothing); value[k] has a column for
 * each coefficient of a level. A cell is determined when its row of the design is a
 * combination of the rows of `use`, that is, when it is orthogonal to every vector
 * of coefficients that changes nothing in `use`. Within a level of one term these
 * are found by a singular value decomposition, which also gives the level's
 * coefficients orthonormal columns. The others are what is left of a random vector
 * after its projection on the rows of `use` (by conjugate gradients on the
 * least-squares problem). */
// [[Rcpp::export]]
LogicalVector determined_cells(const LogicalVector& use, const List& level,
                               const List& value) {
  const int n = use.size(), K = level.size();
  LogicalVector known(n, true);
  // the rows of the design: cell i has the entries row[k](m, i) at from[k][i] + m
  std::vector<std::vector<int>> from(K, std::vector<int>(n, -1));
  std::vector<arma::mat> row(K);
  int p = 0;
  for (int k = 0; k < K; k++) {
    const IntegerVector l = level[k];
    const arma::mat x = arma::trans(as<arma::mat>(value[k]));
    const int q = x.n_rows;
    row[k].zeros(q, n);
    int top = 0;
    for (int i = 0; i < n; i++) if (l[i] != NA_INTEGER) top = std::max(top, l[i]);
    std::vector<std::vector<arma::uword>> all(top), left(top);
    for (int i = 0; i < n; i++) {
      if (l[i] == NA_INTEGER || l[i] < 1) continue;
      all[l[i] - 1].push_back(i);
      if (use[i] == 1) left[l[i] - 1].push_back(i);
    }
    for (int j = 0; j < top; j++) {
      const arma::uvec cells(all[j]);
      if (cells.is_empty()) continue;
      const arma::mat here = x.cols(cells);
      arma::vec s;
      arma::mat U, V;
      if (!left[j].empty()) arma::svd_econ(U, s, V, x.cols(arma::uvec(left[j])), "left");
      const arma::uvec keep = s.is_empty() ? arma::uvec() : arma::uvec(arma::find(s > 1e-9 * s.max()));
      arma::mat to(q, keep.n_elem, arma::fill::zeros);
      for (arma::uword m = 0; m < keep.n_elem; m++) to.col(m) = U.col(keep(m)) / s(keep(m));
      const arma::mat in = keep.is_empty() ? arma::mat(q, q, arma::fill::zeros)
                                           : arma::mat(U.cols(keep) * U.cols(keep).t());
      const arma::mat rest = here - in * here;
      const arma::mat coord = to.t() * here;
      for (arma::uword c = 0; c < cells.n_elem; c++) {
        const int i = cells(c);
        if (arma::norm(rest.col(c)) > 1e-7 * arma::norm(here.col(c))) known[i] = false;
        from[k][i] = p;
        for (arma::uword m = 0; m < keep.n_elem; m++) row[k](m, i) = coord(m, c);
      }
      p += q;
    }
  }
  auto fitted = [&](const std::vector<double>& b, int i) {
    double s = 0;
    for (int k = 0; k < K; k++) {
      if (from[k][i] < 0) continue;
      const double* v = row[k].colptr(i);
      for (arma::uword m = 0; m < row[k].n_rows; m++) s += v[m] * b[from[k][i] + m];
    }
    return s;
  };
  std::vector<int> rows;
  for (int i = 0; i < n; i++) if (use[i] == 1) rows.push_back(i);
  const int h = rows.size();
  std::vector<double> null(p), g(p), d(p), e(h), a(h);
  auto gradient = [&]() {
    std::fill(g.begin(), g.end(), 0.0);
    for (int c = 0; c < h; c++) {
      const int i = rows[c];
      for (int k = 0; k < K; k++) {
        if (from[k][i] < 0) continue;
        const double* v = row[k].colptr(i);
        for (arma::uword m = 0; m < row[k].n_rows; m++) g[from[k][i] + m] += v[m] * e[c];
      }
    }
    double s = 0;
    for (double x : g) s += x * x;
    return s;
  };
  // a random vector, without touching the state of R's generator
  std::mt19937 draw(1234567);
  for (int j = 0; j < p; j++) null[j] = 2.0 * (draw() / 4294967295.0) - 1.0;
  for (int c = 0; c < h; c++) e[c] = fitted(null, rows[c]);
  double now = gradient();
  const double stop = 1e-28 * now;
  d = g;
  const int rounds = 20 * p + 100;
  for (int it = 0; it < rounds && now > stop; it++) {
    double aa = 0;
    for (int c = 0; c < h; c++) {
      a[c] = fitted(d, rows[c]);
      aa += a[c] * a[c];
    }
    if (!(aa > 0)) break;
    const double step = now / aa;
    for (int j = 0; j < p; j++) null[j] -= step * d[j];
    for (int c = 0; c < h; c++) e[c] -= step * a[c];
    const double next = gradient(), b = next / now;
    for (int j = 0; j < p; j++) d[j] = g[j] + b * d[j];
    now = next;
    if (it % 100 == 99) Rcpp::checkUserInterrupt();
  }
  for (int i = 0; i < n; i++) {
    if (!known[i]) continue;
    double length = 0;
    for (int k = 0; k < K; k++) {
      if (from[k][i] >= 0) length += arma::dot(row[k].col(i), row[k].col(i));
    }
    known[i] = std::abs(fitted(null, i)) <= 1e-6 * std::sqrt(length);
  }
  return known;
}

// Allow .Call() only through registered symbol objects, not character strings
// [[Rcpp::init]]
void fect_force_symbols(DllInfo *dll) {
  R_forceSymbols(dll, TRUE);
}
