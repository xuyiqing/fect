#include "fect.h"

// [[Rcpp::export]]
arma::mat YY_adj(arma::mat YYYY, arma::mat EEE, arma::mat I, int use_weight,
                 arma::mat W) {
  arma::mat YY = YYYY;
  if (use_weight == 1) {
    YY = wE_adj(YYYY, EEE, W, I); // e step: expeactation
  } else {
    YY = E_adj(YYYY, EEE, I);
  }
  return YY;
}

/* The fixed effects of a full matrix: the constant, unit and period effects
 * (force) and the extra sets of groups (extra_FE_index_cache: the cells of each).
 *
 * A pass takes the unit, period and group means one after the other. One pass is
 * the least-squares fit when the sets of effects are balanced against each other,
 * as unit, period and region-by-period effects are when no cell lacks a label.
 * Otherwise (units that change groups, cells without a label) the means of a
 * later set disturb those of an earlier one: with one_pass = false the passes
 * repeat on what is left until all means are zero, which is least squares, or
 * until they are at most `enough` times those of the first pass. */
// [[Rcpp::export]]
List Demean(const arma::mat& E, int force, const arma::cube& X_extra_FE,
            const std::vector<std::vector<arma::uvec>>& extra_FE_index_cache,
            bool one_pass = true, double enough = 0) {
  const int T = E.n_rows;
  const int N = E.n_cols;
  double mu = 0;
  arma::mat alpha(N, 1, arma::fill::zeros);
  arma::mat xi(T, 1, arma::fill::zeros);
  arma::mat fit(T, N, arma::fill::zeros);
  arma::mat left = E; // what the effects taken so far leave
  double small = one_pass ? 0 : 1e-10 * arma::abs(E).max();
  const int max_pass = one_pass ? 1 : 10000;

  for (int pass = 0; pass < max_pass; pass++) {
    const double mu_E = accu(left) / (N * T);
    const bool unit = force == 1 || force == 3;
    const bool period = force == 2 || force == 3;
    arma::rowvec alpha_E(N, arma::fill::zeros);
    arma::vec xi_E(T, arma::fill::zeros);
    if (unit) {
      alpha_E = mean(left, 0);
    }
    if (period) {
      xi_E = mean(left, 1);
    }
    double most_alpha = 0, most_xi = 0;
    for (int i = 0; i < N; i++) {
      const double a = unit ? alpha_E(i) - mu_E : 0;
      most_alpha = std::max(most_alpha, std::abs(a));
      alpha(i) += a;
      for (int t = 0; t < T; t++) {
        const double x = period ? xi_E(t) - mu_E : 0;
        fit(t, i) += mu_E + a + x;
        if (unit && period) {
          left(t, i) = left(t, i) - alpha_E(i) - xi_E(t) + mu_E;
        } else {
          left(t, i) -= unit ? alpha_E(i) : period ? xi_E(t) : mu_E;
        }
      }
    }
    for (int t = 0; period && t < T; t++) {
      most_xi = std::max(most_xi, std::abs(xi_E(t) - mu_E));
      xi(t) += xi_E(t) - mu_E;
    }
    mu += mu_E;
    // no cell changes by more than this in the pass
    double step = std::abs(mu_E) + most_alpha + most_xi;
    for (const std::vector<arma::uvec>& groups : extra_FE_index_cache) {
      double most = 0;
      for (const arma::uvec& cells : groups) {
        if (cells.n_elem == 0)
          continue;
        const double m = arma::mean(left.elem(cells));
        for (arma::uword k = 0; k < cells.n_elem; k++) {
          fit[cells[k]] += m;
          left[cells[k]] -= m;
        }
        most = std::max(most, std::abs(m));
      }
      step += most;
    }
    if (step <= small) {
      break;
    }
    if (pass == 0) {
      small = std::max(small, enough * step);
    }
    if (pass % 100 == 99) {
      Rcpp::checkUserInterrupt();
    }
  }

  List result;

  if (force == 1 || force == 3) {
    result["alpha"] = alpha;
  }
  if (force == 2 || force == 3) {
    result["xi"] = xi;
  }

  result["E"] = left;
  result["mu"] = mu;
  result["fit"] = fit;
  return (result);
}

/* Is one pass of Demean() the least-squares fit for these groups? This depends
 * on the labels alone, so it is tried once on a matrix of arbitrary numbers. */
static bool one_pass_is_exact(int T, int N, int force,
                              const arma::cube& X_extra_FE,
                              const std::vector<std::vector<arma::uvec>>& cache) {
  if (X_extra_FE.n_slices == 0) {
    return true;
  }
  arma::mat probe(T, N);
  for (arma::uword i = 0; i < probe.n_elem; i++) {
    double v = std::sin(12.9898 * (i + 1.0)) * 43758.5453;
    probe(i) = v - std::floor(v);
  }
  List first = Demean(probe, force, X_extra_FE, cache, true);
  List second = Demean(as<arma::mat>(first["E"]), force, X_extra_FE, cache, true);
  return arma::abs(as<arma::mat>(second["fit"])).max() < 1e-10;
}

/* The fixed-effects step of cfe_iter: `last` is the step's previous result. When
 * one pass is not enough, it starts from there and leaves a tenth of the change
 * to the next iteration of cfe_iter, which stops only when nothing changes. */
static List fixed_effects_part(const arma::mat& E, int force,
                               const arma::cube& X_extra_FE,
                               const std::vector<std::vector<arma::uvec>>& cache,
                               bool one_pass, const List& last) {
  if (one_pass || last.size() == 0) {
    return Demean(E, force, X_extra_FE, cache, one_pass);
  }
  List add = Demean(E - as<arma::mat>(last["fit"]), force, X_extra_FE, cache,
                    false, 0.1);
  add["fit"] = as<arma::mat>(add["fit"]) + as<arma::mat>(last["fit"]);
  add["mu"] = as<double>(add["mu"]) + as<double>(last["mu"]);
  if (force == 1 || force == 3) {
    add["alpha"] = as<arma::mat>(add["alpha"]) + as<arma::mat>(last["alpha"]);
  }
  if (force == 2 || force == 3) {
    add["xi"] = as<arma::mat>(add["xi"]) + as<arma::mat>(last["xi"]);
  }
  return add;
}

// [[Rcpp::export]]
arma::mat Gamma(const arma::mat E, const arma::mat Z, const arma::mat zzinv,
                arma::uvec gamma_t_group) {
  const int T = E.n_rows;
  const int N = E.n_cols;
  const int p = Z.n_cols;
  arma::uvec uniq = arma::unique(gamma_t_group);
  const int G = uniq.n_elem;

  arma::mat sumE(G, N, arma::fill::zeros);
  arma::ivec cnt(G, arma::fill::zeros);
  for (int t = 0; t < T; ++t) {
    int g = static_cast<int>(gamma_t_group(t));
    sumE.row(g) += E.row(t);
    cnt(g)++;
  }

  arma::mat gamma_group(p, G, arma::fill::zeros); // p x G
  for (int g = 0; g < G; ++g) {
    if (cnt(g) == 0)
      continue;
    arma::vec y_bar = (sumE.row(g) / double(cnt(g))).t(); // N x 1
    gamma_group.col(g) = zzinv * (Z.t() * y_bar);         // p x 1
  }

  arma::mat gamma(p, T, arma::fill::zeros);
  for (int t = 0; t < T; ++t) {
    int g = static_cast<int>(gamma_t_group(t));
    gamma.col(t) = gamma_group.col(g);
  }
  return gamma; // p x T
}

// [[Rcpp::export]]
List gamma_part(arma::mat E, arma::mat Z, arma::mat zzinv,
                arma::uvec gamma_t_group) {
  arma::mat gamma = Gamma(E, Z, zzinv, gamma_t_group);

  arma::mat fit = (Z * gamma).t();

  E = E - fit;

  List result;
  result["E"] = E;
  result["fit"] = fit;
  result["gamma"] = gamma.t();
  return (result);
}

// [[Rcpp::export]]
arma::mat Kappa(const arma::mat E, const arma::mat Q, const arma::mat qqinv,
                arma::uvec kappa_i_group) {
  const int T = E.n_rows;
  const int N = E.n_cols;
  const int q = Q.n_rows;
  const arma::uvec uniq = arma::unique(kappa_i_group);
  const int G = uniq.n_elem;

  arma::mat sumE(T, G, arma::fill::zeros);
  arma::ivec cnt(G, arma::fill::zeros);
  for (int i = 0; i < N; ++i) {
    int g = static_cast<int>(kappa_i_group(i));
    sumE.col(g) += E.col(i);
    cnt(g)++;
  }

  arma::mat kappa_group(G, q, arma::fill::zeros);
  for (int g = 0; g < G; ++g) {
    if (cnt(g) == 0)
      continue;
    arma::vec ybar = sumE.col(g) / double(cnt(g));   // T x 1
    kappa_group.row(g) = (ybar.t() * Q.t()) * qqinv; // 1 x q
  }

  arma::mat kappa(N, q, arma::fill::zeros);
  for (int i = 0; i < N; ++i) {
    int g = static_cast<int>(kappa_i_group(i));
    kappa.row(i) = kappa_group.row(g);
  }
  return kappa;
}

// [[Rcpp::export]]
List kappa_part(arma::mat E, arma::mat Q, arma::mat qqinv,
                arma::uvec kappa_i_group) {
  arma::mat kappa = Kappa(E, Q, qqinv, kappa_i_group);

  arma::mat fit = (kappa * Q).t();

  E = E - fit;

  List result;
  result["E"] = E;
  result["fit"] = fit;
  result["kappa"] = kappa.t();
  return (result);
}

/* Obtain beta */
// [[Rcpp::export]]
arma::mat Beta(arma::cube X, arma::mat xxinv, arma::mat E) {
  int p = X.n_slices;
  arma::mat xy(p, 1, arma::fill::zeros);
  for (int k = 0; k < p; k++) {
    xy(k) = trace(crossprod(X.slice(k), E));
  }
  return (xxinv * xy);
}

/* Obtain beta given weights */
// [[Rcpp::export]]
arma::mat WBeta(arma::cube X, arma::mat xwxinv, arma::mat w, arma::mat E) {
  int p = X.n_slices;
  arma::mat xwy(p, 1, arma::fill::zeros);
  arma::mat w_sr = pow(w, 0.5);
  for (int k = 0; k < p; k++) {
    xwy(k) = trace(crossprod(w_sr % X.slice(k), w_sr % E));
  }
  return (xwxinv * xwy);
}
// [[Rcpp::export]]
List beta_part(arma::mat E, arma::cube XX, arma::mat xxinv, arma::mat W,
               int use_weight) {
  int T = E.n_rows;
  int N = E.n_cols;
  int p = XX.n_slices;
  arma::mat beta(p, 1, arma::fill::zeros);
  if (use_weight == 1) {
    beta = WBeta(XX, xxinv, W, E);
  } else {
    beta = Beta(XX, xxinv, E);
  }

  arma::mat fit(T, N, arma::fill::zeros);
  for (int i = 0; i < p; i++) {
    fit = fit + XX.slice(i) * beta(i);
  }

  E = E - fit;

  List result;
  result["E"] = E;
  result["fit"] = fit;
  result["beta"] = beta;
  return (result);
}

// [[Rcpp::export]]
List ife_part(arma::mat E, int r) {
  int T = E.n_rows;
  int N = E.n_cols;

  List pf;
  arma::mat F(T, r, arma::fill::zeros);
  arma::mat L(N, r, arma::fill::zeros);
  arma::mat VNT(r, r);
  pf = panel_factor(E, r);
  F = as<arma::mat>(pf["factor"]);
  L = as<arma::mat>(pf["lambda"]);
  VNT = as<arma::mat>(pf["VNT"]);

  arma::mat fit(T, N, arma::fill::zeros);
  fit = F * L.t();
  E = E - fit;
  List result;
  result["factor"] = F;
  result["lambda"] = L;
  result["VNT"] = VNT;
  result["fit"] = fit;
  result["E"] = E;
  return (result);
}

/* Unit-level and period-level CFE inputs (#168).
 *
 * R carries Z, Q and the gamma and kappa labels as T x N x p arrays and
 * fills them so that a unit-level input (Z, kappa) is the same in every
 * period and a period-level input (Q, gamma) the same for every unit.
 * These read them back as an N x p or a T x p matrix and stop if the
 * array is not filled that way, so that no fit can again depend on the
 * first period or the first unit.
 */
arma::mat cfe_unit_level(const arma::cube& X, const char* name) {
  arma::mat out(X.n_cols, X.n_slices, arma::fill::zeros);
  for (arma::uword k = 0; k < X.n_slices; ++k) {
    const arma::mat& S = X.slice(k);
    arma::rowvec first = S.row(0);
    for (arma::uword t = 1; t < S.n_rows; ++t) {
      if (arma::any(S.row(t) != first)) {
        Rcpp::stop("internal error in fect: %s (slice %d) differs across "
                   "periods within a unit; please report this at "
                   "https://github.com/xuyiqing/fect/issues",
                   name, static_cast<int>(k) + 1);
      }
    }
    out.col(k) = first.t();
  }
  return out;
}

arma::mat cfe_period_level(const arma::cube& X, const char* name) {
  arma::mat out(X.n_rows, X.n_slices, arma::fill::zeros);
  for (arma::uword k = 0; k < X.n_slices; ++k) {
    const arma::mat& S = X.slice(k);
    arma::colvec first = S.col(0);
    for (arma::uword i = 1; i < S.n_cols; ++i) {
      if (arma::any(S.col(i) != first)) {
        Rcpp::stop("internal error in fect: %s (slice %d) differs across "
                   "units within a period; please report this at "
                   "https://github.com/xuyiqing/fect/issues",
                   name, static_cast<int>(k) + 1);
      }
    }
    out.col(k) = first;
  }
  return out;
}

/* A basis for the variables V (n x p: Z by unit, or Q by period) that a set of
 * coefficients loads on: orthogonal columns of length one, around the mean of V
 * when the period (Z) or unit (Q) effects, or extra effects, absorb a constant. The model is the
 * same as with V itself. With V itself the coefficients and the effects undo
 * each other's steps when V has a large mean, as a trend in calendar years has,
 * and the loop stops far from the fit (before 2.5.4, often without a message).
 * `back` turns the coefficients on the basis into those on V.
 * Where no effects absorb a constant (force = "none", or trends without unit
 * effects), V stays as it is, and `rest` is the part of a constant that V does
 * not span: a constant equals use * one + rest. See RestStep. */
struct CfeBasis {
  arma::mat use;     // n x m
  arma::mat back;    // p x m
  arma::rowvec mean; // 1 x p
  arma::vec one;     // m
  arma::vec rest;    // n, empty when not used
};

static CfeBasis cfe_basis(arma::mat V, bool center) {
  CfeBasis b;
  b.mean.zeros(V.n_cols);
  arma::rowvec scale(V.n_cols, arma::fill::ones);
  for (arma::uword j = 0; j < V.n_cols; j++) {
    const double size = arma::norm(V.col(j));
    if (center) {
      b.mean(j) = arma::mean(V.col(j));
      V.col(j) -= b.mean(j);
    }
    const double left = arma::norm(V.col(j));
    if (left > 1e-9 * size) {
      scale(j) = left;
      V.col(j) /= left;
    } else {
      V.col(j).zeros(); // constant, so the effects absorb it
    }
  }
  arma::mat U, R;
  arma::vec s;
  arma::svd_econ(U, s, R, V);
  arma::uvec keep = arma::find(s > 1e-10);
  b.use = U.cols(keep);
  b.back = arma::diagmat(1 / scale.t()) * R.cols(keep) *
           arma::diagmat(1 / arma::vec(s.elem(keep)));
  b.one.zeros(b.use.n_cols);
  if (!center && b.use.n_cols > 0) {
    arma::vec rest(V.n_rows, arma::fill::ones);
    for (int pass = 0; pass < 2; pass++) {
      const arma::vec on = b.use.t() * rest;
      b.one += on;
      rest -= b.use * on;
    }
    if (arma::norm(rest) > 1e-8 * std::sqrt(double(V.n_rows))) {
      b.rest = rest;
    }
  }
  return b;
}

/* The step of the trends: the regression of what the rest of the model leaves on the
 * trends and unit effects, over the cells in use. In a model without unit effects it
 * is on the trends and the terms that are constant over time (see RestStep). The
 * other steps fill the other cells in with the current fit. For trends that creeps to
 * the solution when many cells at the end of a unit are not in use, as after
 * treatment or in the folds of a cross-validation. */
struct TrendStep {
  bool effects = false; // does the model have unit effects?
  arma::mat root;     // T x N: the square root of a cell's weight, 0 when not in use
  arma::rowvec total; // N: the weight of a unit's cells (1 for a unit without a cell)
  arma::mat mean;     // m x N: the mean of the trends over a unit's cells
  arma::mat solve;    // m x (T * N): turns root % residuals into a group's coefficients
  arma::mat coef;     // m x N
  // without unit effects: `rest` of the basis over a unit's cells
  arma::mat left;     // T x N: root % rest, less its regression on a group's trends
  arma::mat on_rest;  // m x N: the coefficients of that regression
};

static TrendStep trend_step(const arma::mat& q, const arma::vec& rest, bool effects,
                            const arma::uvec& group, const arma::mat& I,
                            const arma::mat& W, int use_weight) {
  TrendStep s;
  const arma::uword T = I.n_rows, N = I.n_cols, m = q.n_cols;
  s.effects = effects;
  s.root = use_weight == 1 ? arma::mat(arma::sqrt(W % I)) : I;
  const arma::mat w = arma::square(s.root);
  s.total = arma::sum(w, 0);
  s.total.elem(arma::find(s.total <= 0)).ones();
  s.mean.zeros(m, N);
  if (effects) {
    s.mean = q.t() * w;
    s.mean.each_row() /= s.total;
  }
  s.solve.zeros(m, T * N);
  s.left.zeros(T, rest.n_elem > 0 ? N : 0);
  s.on_rest.zeros(m, N);
  for (arma::uword g = 0; g <= group.max(); g++) {
    const arma::uvec units = arma::find(group == g);
    if (units.n_elem == 0 || m == 0) {
      continue;
    }
    arma::mat X(T * units.n_elem, m);
    double size = 0; // of the trends before a unit's mean is taken out
    for (arma::uword j = 0; j < units.n_elem; j++) {
      const arma::uword i = units(j);
      arma::mat d = q.each_row() - s.mean.col(i).t();
      X.rows(j * T, (j + 1) * T - 1) = d.each_col() % s.root.col(i);
      size += arma::accu(arma::sum(arma::square(q), 1) % w.col(i));
    }
    // a combination of trends that the cells do not show keeps its coefficient of 0
    arma::mat U, V;
    arma::vec d;
    arma::svd_econ(U, d, V, X);
    const arma::uvec keep =
        arma::find(d > std::max(1e-9 * d.max(), 1e-13 * std::sqrt(size)));
    const arma::mat inverse =
        V.cols(keep) * arma::diagmat(1 / d.elem(keep)) * U.cols(keep).t();
    for (arma::uword j = 0; j < units.n_elem; j++) {
      s.solve.cols(units(j) * T, (units(j) + 1) * T - 1) =
          inverse.cols(j * T, (j + 1) * T - 1);
    }
    if (rest.n_elem > 0) {
      arma::mat r = s.root.cols(units);
      r.each_col() %= rest;
      const arma::vec y = arma::vectorise(r);
      s.on_rest.each_col(units) = arma::vec(inverse * y);
      s.left.cols(units) = arma::reshape(y - U.cols(keep) * (U.cols(keep).t() * y), T, units.n_elem);
    }
  }
  return s;
}

/* The change of the trends' coefficients, given the residuals */
static arma::mat trend_change(const TrendStep& s, const arma::uvec& group,
                              const arma::mat& we) {
  const arma::uword T = we.n_rows;
  arma::mat by_group(s.solve.n_rows, group.max() + 1, arma::fill::zeros);
  for (arma::uword i = 0; i < we.n_cols; i++) {
    by_group.col(group(i)) += s.solve.cols(i * T, (i + 1) * T - 1) * we.col(i);
  }
  return by_group.cols(group);
}

/* One step in a model with unit effects, given the residuals: updates the
 * coefficients and returns the change of the unit effects. */
static arma::rowvec trend_update(TrendStep& s, const arma::uvec& group,
                                 const arma::mat& e) {
  const arma::mat we = s.root % e;
  const arma::mat add = trend_change(s, group, we);
  s.coef += add;
  return arma::sum(s.root % we, 0) / s.total - arma::sum(s.mean % add, 0);
}

/* Trends in, say, calendar years are nearly constant, so without unit effects the
 * constant of the model (or a term on Z that is the same in every period) and the
 * trends mostly undo each other's steps, and the loop stops far from the fit. The
 * step of the trends therefore also fits `rest` of their basis, at right angles to
 * the trends, with coefficients in the span of the terms that are constant over
 * time: the constant, Z, and the extra effects of groups of units. This leaves the
 * model the same. The step of Z does the same with the terms that are constant over
 * units: the constant, Q, and the extra effects of periods. */
struct RestStep {
  bool on = false;
  CfeBasis span;   // of the terms' values, one column each
  arma::ivec term; // the constant: -1; column j of Z or Q: j; an extra effect: -2
  arma::vec coef;  // the last step's coefficients of `rest`, one for each unit (period)
};

static RestStep rest_step(const CfeBasis& basis, const arma::mat& V,
                          const arma::uvec& used, const arma::cube& X_extra_FE,
                          bool by_unit, const arma::uvec& group) {
  RestStep s;
  if (basis.rest.n_elem == 0) {
    return s;
  }
  const arma::uword n = group.n_elem;
  std::vector<arma::vec> col(1, arma::vec(n, arma::fill::ones));
  std::vector<int> term(1, -1);
  // the values must not differ within a group that shares a trend
  auto add = [&](const arma::vec& v, int j) {
    std::vector<double> first(n, NA_REAL);
    for (arma::uword i = 0; i < n; i++) {
      double& f = first[group(i)];
      if (std::isnan(f)) {
        f = v(i);
      } else if (f != v(i)) {
        return;
      }
    }
    col.push_back(v);
    term.push_back(j);
  };
  for (arma::uword j : used) {
    add(V.col(j), j);
  }
  for (arma::uword k = 0; k < X_extra_FE.n_slices; k++) {
    // The effects of a set can add up to a number for each unit when groups that
    // share a unit have the same one: region-by-block effects contain one number
    // for each region. So take the sets of units that shared groups connect.
    const arma::mat lab = by_unit ? arma::mat(X_extra_FE.slice(k)) : arma::mat(X_extra_FE.slice(k).t());
    const arma::vec given = lab.elem(arma::find_finite(lab));
    const arma::vec uniq = arma::unique(given);
    IntegerMatrix level(lab.n_rows, n);
    LogicalMatrix use(lab.n_rows, n);
    for (arma::uword i = 0; i < n; i++) {
      for (arma::uword t = 0; t < lab.n_rows; t++) {
        const bool has = std::isfinite(lab(t, i));
        use(t, i) = has;
        level(t, i) = has ? 1 + (std::lower_bound(uniq.begin(), uniq.end(), lab(t, i)) - uniq.begin()) : 0;
      }
    }
    const IntegerVector set = connected_levels(use, level, uniq.n_elem)["level"];
    arma::vec own(n, arma::fill::zeros);
    for (arma::uword i = 0; i < n; i++) {
      for (arma::uword t = 0; own(i) == 0 && t < lab.n_rows; t++) {
        if (use(t, i)) {
          own(i) = set[level(t, i) - 1];
        }
      }
    }
    for (double g : arma::vec(arma::unique(own))) {
      add(arma::conv_to<arma::vec>::from(own == g), -2);
    }
  }
  arma::mat all(n, col.size());
  for (std::size_t j = 0; j < col.size(); j++) {
    all.col(j) = col[j];
  }
  s.on = true;
  s.span = cfe_basis(all, false);
  s.term = arma::conv_to<arma::ivec>::from(term);
  s.coef.zeros(n);
  return s;
}

/* `on_rest`: for each unit (period), its cells times basis.rest */
static void rest_update(RestStep& s, const CfeBasis& basis, const arma::vec& on_rest) {
  s.coef = s.span.use * (s.span.use.t() * on_rest) / arma::dot(basis.rest, basis.rest);
}

/* One step of the trends in a model without unit effects, given the residuals: the
 * regression on the trends of each group and on `rest` times the terms of the span.
 * The span's values are the same for the units of a group. So this is a regression of
 * the units on the span, of what the trends leave of `rest` and of the residuals. */
static void trend_rest_update(TrendStep& s, RestStep& rest, const arma::uvec& group,
                              const arma::mat& e) {
  const arma::mat we = s.root % e;
  s.coef += trend_change(s, group, we);
  if (!rest.on) {
    return;
  }
  const arma::vec size = arma::sqrt(arma::sum(arma::square(s.left), 0).t());
  arma::vec y = arma::sum(s.left % we, 0).t();
  arma::mat X = rest.span.use;
  for (arma::uword i = 0; i < size.n_elem; i++) {
    y(i) = size(i) > 0 ? y(i) / size(i) : 0.0;
    X.row(i) *= size(i);
  }
  arma::mat U, V;
  arma::vec d;
  arma::svd_econ(U, d, V, X);
  const arma::uvec keep = arma::find(d > 1e-9 * d.max());
  const arma::vec add = rest.span.use *
      (V.cols(keep) * ((U.cols(keep).t() * y) / d.elem(keep)));
  rest.coef += add;
  s.coef -= s.on_rest.each_row() % add.t();
}

/* The coefficients of the terms that the step's share of a constant belongs to */
static arma::vec rest_terms(const RestStep& s) {
  return s.span.back * (s.span.use.t() * s.coef);
}

/* Do the extra fixed effects absorb a constant for each class of cells (part,
 * T x N: the kappa group of the unit, or the block of periods in gamma)? A set
 * does when every one of its groups lies within one class. Cells without a label
 * have no outcome. */
static bool extra_FE_absorb(const std::vector<std::vector<arma::uvec>>& cache,
                            const arma::umat& part) {
  for (const std::vector<arma::uvec>& groups : cache) {
    bool nested = groups.size() > 0;
    for (const arma::uvec& cells : groups) {
      for (arma::uword i = 1; nested && i < cells.n_elem; i++) {
        nested = part(cells(i)) == part(cells(0));
      }
    }
    if (nested) {
      return true;
    }
  }
  return false;
}

/* Obtain cfe;
 *
 * Z: N x p_z, one row per unit (time-invariant covariates); Q: p_q x T, one
 *   column per period (time trends); gamma_labels: T x p_gamma, the group
 *   label of each period for each gamma; kappa_labels: N x p_kappa, the
 *   group label of each unit for each kappa. Labels are mapped to 0-based
 *   groups in the order of their sorted unique values.
 *
 * fit_init: optional warm-start matrix (TT x N) to seed the EM loop.
 *   When non-null and shape matches Y, replaces the default `fit = Y0`
 *   initialization. Intended for partial warm-start during bootstrap:
 *   pass the auxiliary-only prediction surface from the cached main fit
 *   (Y.ct - factor %*% t(lambda)) so the EM can converge faster on
 *   per-replicate data without anchoring the (factor, lambda) basin.
 *   See ref/v242-warm-start-investigation/partial-warm-design.md.
 */
// [[Rcpp::export]]
List cfe_iter(const arma::cube& XX, const arma::mat& xxinv,
              const arma::cube& X_extra_FE, const arma::mat& Z,
              const arma::mat& Q, const arma::mat& gamma_labels,
              const arma::mat& kappa_labels, Rcpp::List Zgamma_id,
              Rcpp::List kappaQ_id, const arma::mat& Y, const arma::mat& Y0,
              const arma::mat& I, const arma::mat& W, const arma::mat& beta0,
              int force, int r, double tolerate, int max_iter,
              Rcpp::Nullable<Rcpp::NumericMatrix> fit_init = R_NilValue) {
  int T = Y.n_rows;
  int N = Y.n_cols;
  int p = XX.n_slices;
  int p_gamma = gamma_labels.n_cols;
  int p_kappa = kappa_labels.n_cols;
  double dif = 1.0;
  double dif1 = 1.0;
  double dif2 = 1.0;
  double dif2_tol = 0.0;
  double dif3 = 1.0;
  double dif3_tol = 0.0;
  double dif4 = 1.0;
  double dif5 = 1.0;
  int niter = 0;
  int overall_converged_count = 0;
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

  arma::mat e(T, N, arma::fill::zeros); // residual
  arma::mat YY = Y;
  arma::mat YYY = Y;

  List result1;
  std::vector<List> result2(p_gamma);
  std::vector<List> result3(p_kappa);
  List result4;
  List result5;

  arma::mat fit(T, N, arma::fill::zeros);
  arma::mat fit_old(T, N, arma::fill::ones);

  arma::mat fit1(T, N, arma::fill::zeros);
  arma::mat fit1_old(T, N, arma::fill::ones);

  arma::cube fit2(T, N, p_gamma, arma::fill::zeros);
  arma::mat fit2sum = arma::sum(fit2, 2);
  arma::mat fit2leftsum(T, N, arma::fill::zeros);
  arma::cube fit2_old(T, N, p_gamma, arma::fill::ones);

  arma::cube fit3(T, N, p_kappa, arma::fill::zeros);
  arma::mat fit3sum = arma::sum(fit3, 2);
  arma::cube fit3_old(T, N, p_kappa, arma::fill::ones);

  arma::mat fit4(T, N, arma::fill::zeros);
  arma::mat fit4_old(T, N, arma::fill::ones);

  arma::mat fit5(T, N, arma::fill::zeros);
  arma::mat fit5_old(T, N, arma::fill::ones);

  arma::mat FE(T, N, arma::fill::zeros);

  // Warm-start init: if fit_init provided and shape matches, seed the EM
  // with it; otherwise fall back to fit = Y0 (cold-start, pre-2.4.3).
  arma::mat warm_init = Y0;
  if (fit_init.isNotNull()) {
    arma::mat fi = Rcpp::as<arma::mat>(fit_init);
    if (fi.n_rows == static_cast<arma::uword>(T) &&
        fi.n_cols == static_cast<arma::uword>(N)) {
      warm_init = fi;
    }
  }
  std::vector<TrendStep> q_step(p_kappa);
  std::vector<RestStep> z_rest(p_gamma), q_rest(p_kappa);
  auto start = [&]() {
    fit = warm_init;
    fit_old = fit;
    fit1.zeros();
    for (int i = 0; i < p; i++) {
      fit1 = fit1 + XX.slice(i) * beta0(i);
    }
    fit2.zeros();
    fit2sum.zeros();
    fit3.zeros();
    fit3sum.zeros();
    fit4.zeros();
    fit5.zeros();
    fit1_old.ones();
    fit2_old.ones();
    fit3_old.ones();
    fit4_old.ones();
    fit5_old.ones();
    result4 = List();
    FE = fit - fit1; // fit4 + fit5
    for (TrendStep& s : q_step) {
      s.coef.zeros();
    }
    for (RestStep& s : q_rest) {
      s.coef.zeros();
    }
    dif = dif1 = dif4 = dif5 = 1.0;
    dif2_tol = dif3_tol = 0.0;
    niter = 0;
    overall_converged_count = 0;
  };
  const double noise = 1e-12 * arma::norm(Y, "fro");
  start();

  int p_extra_FE = X_extra_FE.n_slices;
  std::vector<std::vector<arma::uvec>> extra_FE_index_cache;
  extra_FE_index_cache.resize(p_extra_FE);

  if (p_extra_FE > 0) {
    for (int i = 0; i < p_extra_FE; i++) {
      // each cell belongs to the group its label names; a cell without a
      // label (NA in R: an absent cell of an unbalanced panel) is in no
      // group (#171)
      arma::mat lab = X_extra_FE.slice(i);
      arma::vec lab_v = arma::vectorise(lab);
      arma::vec uniq = arma::unique(lab_v.elem(arma::find_finite(lab_v)));
      std::vector<arma::uvec> idx_list;
      idx_list.reserve(uniq.n_elem);
      for (unsigned int g = 0; g < uniq.n_elem; g++) {
        arma::uvec idx = arma::find(lab == uniq(g));
        if (idx.n_elem > 0) {
          idx_list.push_back(idx);
        }
      }
      extra_FE_index_cache[i] = idx_list;
    }
  }

  std::vector<arma::uvec> gamma_t_group(p_gamma);
  std::vector<arma::uvec> Zgamma_id_raw(p_gamma);
  std::vector<CfeBasis> z_basis(p_gamma);
  for (int k = 0; k < p_gamma; ++k) {
    arma::uvec raw_labels(T);
    for (int t = 0; t < T; ++t) {
      raw_labels(t) = static_cast<unsigned int>(gamma_labels(t, k));
    }

    arma::uvec uniq = arma::unique(raw_labels);
    arma::uvec mapped(T);
    for (int t = 0; t < T; ++t) {
      arma::uvec pos = arma::find(uniq == raw_labels(t), 1);
      unsigned int idx =
          (pos.n_elem > 0) ? static_cast<unsigned int>(pos(0)) : 0u;
      mapped(t) = idx;
    }
    gamma_t_group[k] = std::move(mapped);

    Rcpp::IntegerVector v = Zgamma_id[k];
    arma::uvec raw = Rcpp::as<arma::uvec>(v);
    raw.transform([](arma::uword x) { return x > 0 ? x - 1 : 0; });
    Zgamma_id_raw[k] = std::move(raw);

    arma::umat part(T, N);
    part.each_col() = gamma_t_group[k];
    z_basis[k] = cfe_basis(Z.cols(Zgamma_id_raw[k]),
                           force == 2 || force == 3 ||
                               extra_FE_absorb(extra_FE_index_cache, part));
  }

  std::vector<arma::uvec> kappa_i_group(p_kappa);
  std::vector<arma::uvec> kappaQ_id_raw(p_kappa);
  std::vector<CfeBasis> q_basis(p_kappa);
  for (int k = 0; k < p_kappa; ++k) {
    arma::uvec raw_labels(N);
    for (int i = 0; i < N; ++i) {
      raw_labels(i) = static_cast<unsigned int>(kappa_labels(i, k));
    }

    arma::uvec uniq = arma::unique(raw_labels);
    arma::uvec mapped(N);
    for (int i = 0; i < N; ++i) {
      arma::uvec pos = arma::find(uniq == raw_labels(i), 1);
      unsigned int idx =
          (pos.n_elem > 0) ? static_cast<unsigned int>(pos(0)) : 0u;
      mapped(i) = idx;
    }
    kappa_i_group[k] = std::move(mapped);

    Rcpp::IntegerVector v = kappaQ_id[k];
    arma::uvec raw = Rcpp::as<arma::uvec>(v);
    raw.transform([](arma::uword x) { return x > 0 ? x - 1 : 0; });
    kappaQ_id_raw[k] = std::move(raw);

    arma::umat part(T, N);
    part.each_row() = kappa_i_group[k].t();
    q_basis[k] = cfe_basis(Q.rows(kappaQ_id_raw[k]).t(),
                           force == 1 || force == 3 ||
                               extra_FE_absorb(extra_FE_index_cache, part));
  }

  arma::uvec z_used, q_used;
  for (const arma::uvec& j : Zgamma_id_raw) {
    z_used = arma::unique(arma::join_cols(z_used, j));
  }
  for (const arma::uvec& j : kappaQ_id_raw) {
    q_used = arma::unique(arma::join_cols(q_used, j));
  }
  for (int k = 0; k < p_gamma; ++k) {
    z_rest[k] = rest_step(z_basis[k], Q.t(), q_used, X_extra_FE, false, gamma_t_group[k]);
  }
  for (int k = 0; k < p_kappa; ++k) {
    q_rest[k] = rest_step(q_basis[k], Z, z_used, X_extra_FE, true, kappa_i_group[k]);
  }

  for (int k = 0; k < p_kappa; ++k) {
    q_step[k] = trend_step(q_basis[k].use, q_basis[k].rest, force == 1 || force == 3,
                           kappa_i_group[k], I, W, use_weight);
    q_step[k].coef.zeros(q_basis[k].use.n_cols, N);
  }

  const bool one_pass =
      one_pass_is_exact(T, N, force, X_extra_FE, extra_FE_index_cache);

  int stop_burnin = 0;
  while (((dif > tolerate) || (dif1 > tolerate) || dif2_tol || dif3_tol ||
          (dif4 > tolerate) || (dif5 > tolerate)) &&
         (niter <= max_iter)) {
    YYY = E_adj(Y, fit, I);
    result1 = beta_part(YYY - fit2sum - fit3sum - FE, XX, xxinv, W, use_weight);
    fit1 = as<arma::mat>(result1["fit"]);

    for (int k = 0; k < p_gamma; ++k) {
      fit2leftsum = fit2sum - fit2.slice(k);
      YY = YY_adj(YYY - fit1 - fit3sum - FE - fit2leftsum, fit2.slice(k), I,
                  use_weight, W);
      const arma::mat& z = z_basis[k].use;
      result2[k] = gamma_part(YY, z, arma::eye(z.n_cols, z.n_cols), gamma_t_group[k]);
      fit2.slice(k) = as<arma::mat>(result2[k]["fit"]);
      if (z_rest[k].on) {
        rest_update(z_rest[k], z_basis[k], YY * z_basis[k].rest);
        fit2.slice(k) += z_rest[k].coef * z_basis[k].rest.t();
      }
      fit2sum = arma::sum(fit2, 2);
    }

    for (int k = 0; k < p_kappa; ++k) {
      const arma::mat left = Y - fit1 - fit2sum - fit3sum - FE;
      if (!q_step[k].effects) {
        trend_rest_update(q_step[k], q_rest[k], kappa_i_group[k], left);
        fit3.slice(k) = q_basis[k].use * q_step[k].coef;
        if (q_rest[k].on) {
          fit3.slice(k) += q_basis[k].rest * q_rest[k].coef.t();
        }
      } else {
        const arma::rowvec shift = trend_update(q_step[k], kappa_i_group[k], left);
        fit3.slice(k) = q_basis[k].use * q_step[k].coef;
        fit4.each_row() += shift;
        FE.each_row() += shift;
        if (result4.size() > 0) { // where the step of the effects starts
          const double m = arma::mean(shift);
          result4["fit"] = fit4;
          result4["mu"] = as<double>(result4["mu"]) + m;
          result4["alpha"] = arma::mat(as<arma::mat>(result4["alpha"]) + shift.t() - m);
        }
      }
      result3[k] = List::create(Named("kappa") = q_step[k].coef);
      fit3sum = arma::sum(fit3, 2);
    }
    if (p_kappa > 0) {
      // the next steps fill the cells not in use in with the new trends
      YYY = E_adj(Y, fit1 + fit2sum + fit3sum + FE, I);
    }

    YY = YY_adj(YYY - fit1 - fit2sum - fit3sum - fit5, FE - fit5, I, use_weight,
                W);
    result4 = fixed_effects_part(YY, force, X_extra_FE, extra_FE_index_cache,
                                 one_pass, result4);
    fit4 = as<arma::mat>(result4["fit"]);

    YY = YY_adj(YYY - fit1 - fit2sum - fit3sum - fit4, FE - fit4, I, use_weight,
                W);
    if (use_weight == 1 && stop_burnin == 0) {
      r_burnin = d - niter;
      if (r_burnin <= r) {
        r_burnin = r;
      }
      result5 = ife_part(YY, r_burnin);
    } else {
      result5 = ife_part(YY, r);
    }
    fit5 = as<arma::mat>(result5["fit"]);

    FE = fit4 + fit5;
    fit = fit1 + fit2sum + fit3sum + fit4 + fit5;

    dif = r > 0 ? fit_change(fit, fit_old, W, use_weight, noise)
                : fit_change_rest(fit, fit_old, Y, I, W, use_weight, noise);

    // the change of one part relative to its size; none when it is rounding error
    // of the whole fit, as for a part that is zero in the solution
    const double part_noise = std::max(noise, 1e-12 * arma::norm(fit_old, "fro"));
    auto change = [part_noise](const arma::mat& now, const arma::mat& old) {
      const double d = arma::norm(now - old, "fro");
      return d > 0 && d <= part_noise ? 0.0 : d / arma::norm(old, "fro");
    };
    dif1 = r > 0 ? change(fit1, fit1_old)
                 : fit_change_rest(fit1, fit1_old, Y - fit + fit1, I, W, use_weight, noise);

    dif2_tol = 0.0;
    for (int k = 0; k < p_gamma; ++k) {
      dif2 = change(fit2.slice(k), fit2_old.slice(k));
      dif2_tol = dif2_tol || (dif2 > tolerate);
    }

    dif3_tol = 0.0;
    for (int k = 0; k < p_kappa; ++k) {
      dif3 = change(fit3.slice(k), fit3_old.slice(k));
      dif3_tol = dif3_tol || (dif3 > tolerate);
    }

    dif4 = change(fit4, fit4_old);
    dif5 = change(fit5, fit5_old);

    if (dif < tolerate && dif1 < tolerate) {
        overall_converged_count++;
    } else {
        overall_converged_count = 0;
    }

    const bool done = overall_converged_count >= 3 ||
        !((dif > tolerate) || (dif1 > tolerate) || dif2_tol || dif3_tol ||
          (dif4 > tolerate) || (dif5 > tolerate));
    if (done && use_weight == 1 && stop_burnin == 0 && r_burnin > r) {
      // The first rounds of a weighted fit have more factors than the model. A fit
      // that settles there is not the model's: start again with r factors, as
      // fe_ad_inter_iter() does.
      stop_burnin = 1;
      start();
      continue;
    }
    if (overall_converged_count >= 3) {
        break;
    }

    fit_old = fit;
    fit1_old = fit1;
    fit2_old = fit2;
    fit3_old = fit3;
    fit4_old = fit4;
    fit5_old = fit5;

    niter = niter + 1;
  }
  e = FE_adj(Y - fit, I);
  if (arma::accu(abs(fit5)) < 1e-10) {
    validF = 0;
  }

  // the coefficients on Z (T x p) and Q (q x N) as given: the constants that
  // the bases left out go back into the period and unit effects
  double mu = as<double>(result4["mu"]);
  arma::vec alpha_shift(N, arma::fill::zeros), xi_shift(T, arma::fill::zeros);
  List gamma_list(p_gamma);
  for (int k = 0; k < p_gamma; ++k) {
    arma::mat gamma = as<arma::mat>(result2[k]["gamma"]);
    if (z_rest[k].on) {
      gamma -= z_rest[k].coef * z_basis[k].one.t();
    }
    gamma = gamma * z_basis[k].back.t();
    if (force == 2 || force == 3) {
      xi_shift += gamma * z_basis[k].mean.t();
    }
    gamma_list[k] = gamma;
  }
  List kappa_list(p_kappa);
  for (int k = 0; k < p_kappa; ++k) {
    arma::mat kappa = as<arma::mat>(result3[k]["kappa"]);
    if (q_rest[k].on) {
      kappa -= q_basis[k].one * q_rest[k].coef.t();
    }
    kappa = q_basis[k].back * kappa;
    if (force == 1 || force == 3) {
      alpha_shift += (q_basis[k].mean * kappa).t();
    }
    kappa_list[k] = kappa;
  }
  mu -= arma::mean(alpha_shift) + arma::mean(xi_shift);
  // what the steps fitted for the terms without a trend (see RestStep) goes to
  // these terms; the share of the extra effects is in `fit` alone, as they are
  for (int k = 0; k < p_kappa; ++k) {
    if (q_rest[k].on) {
      const arma::vec b = rest_terms(q_rest[k]);
      for (arma::uword j = 0; j < b.n_elem; j++) {
        if (q_rest[k].term(j) == -1) {
          mu += b(j);
        }
        for (int m = 0; q_rest[k].term(j) >= 0 && m < p_gamma; ++m) {
          const arma::uvec at = arma::find(Zgamma_id_raw[m] == static_cast<arma::uword>(q_rest[k].term(j)));
          if (at.n_elem > 0) {
            arma::mat gamma = gamma_list[m];
            gamma.col(at(0)) += b(j);
            gamma_list[m] = gamma;
            break;
          }
        }
      }
    }
  }
  for (int k = 0; k < p_gamma; ++k) {
    if (z_rest[k].on) {
      const arma::vec b = rest_terms(z_rest[k]);
      for (arma::uword j = 0; j < b.n_elem; j++) {
        if (z_rest[k].term(j) == -1) {
          mu += b(j);
        }
        for (int m = 0; z_rest[k].term(j) >= 0 && m < p_kappa; ++m) {
          const arma::uvec at = arma::find(kappaQ_id_raw[m] == static_cast<arma::uword>(z_rest[k].term(j)));
          if (at.n_elem > 0) {
            arma::mat kappa = kappa_list[m];
            kappa.row(at(0)) += b(j);
            kappa_list[m] = kappa;
            break;
          }
        }
      }
    }
  }

  List result;
  result["mu"] = mu;
  if (force == 1 || force == 3) {
    result["alpha"] = arma::mat(as<arma::mat>(result4["alpha"]) - (alpha_shift - arma::mean(alpha_shift)));
  }
  if (force == 2 || force == 3) {
    result["xi"] = arma::mat(as<arma::mat>(result4["xi"]) - (xi_shift - arma::mean(xi_shift)));
  }
  result["niter"] = niter;
  result["e"] = e;
  result["beta"] = result1["beta"];
  result["fit"] = fit;
  result["validF"] = validF;

  result["lambda"] = result5["lambda"];
  result["factor"] = result5["factor"];
  result["VNT"] = result5["VNT"];

  if (use_weight == 1) {
    result["burn_in"] = abs(1 - stop_burnin);
  }

  result["gamma"] = gamma_list;
  result["kappa"] = kappa_list;
  return (result);
}