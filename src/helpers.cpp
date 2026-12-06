#include "helpers.h"
#include "EL.h"
#include <RcppEigen.h>
#include <cfloat>
#include <cmath>
#include <functional>
#include <map>
#include <string>

std::function<Eigen::MatrixXd(const Eigen::Ref<const Eigen::MatrixXd> &,
                              const Eigen::Ref<const Eigen::VectorXd> &)>
set_g_fn(const std::string method) {
  std::map<std::string, std::function<Eigen::MatrixXd(
                            const Eigen::Ref<const Eigen::MatrixXd> &,
                            const Eigen::Ref<const Eigen::VectorXd> &)>>
      g_map{{{"mean", g_mean},
             {"sd", g_sd},
             {"lm", g_lm},
             {"gaussian_identity", g_lm},
             {"gaussian_log", g_gauss_log},
             {"gaussian_inverse", g_gauss_inverse},
             {"binomial_logit", g_bin_logit},
             {"binomial_probit", g_bin_probit},
             {"binomial_log", g_bin_log},
             {"poisson_log", g_poi_log},
             {"poisson_identity", g_poi_identity},
             {"poisson_sqrt", g_poi_sqrt},
             {"quasipoisson_log", g_qpoi_log},
             {"quasipoisson_identity", g_qpoi_identity},
             {"quasipoisson_sqrt", g_qpoi_sqrt}}};
  return g_map[method];
}

// Weights of the weighted Jacobian of the estimating functions: first
// derivatives of the pseudo-logarithm evaluated at 1 + g * l.
Eigen::ArrayXd pseudo_dlog(const Eigen::Ref<const Eigen::VectorXd> &l,
                           const Eigen::Ref<const Eigen::MatrixXd> &g,
                           const Eigen::Ref<const Eigen::ArrayXd> &w,
                           const bool weighted) {
  const Eigen::ArrayXd x = (Eigen::VectorXd::Ones(g.rows()) + g * l).array();
  return weighted ? PseudoLog(x, w).dplog : PseudoLog(x, Eigen::ArrayXd()).dplog;
}

// Orthonormal basis of the null space of a full row rank matrix a.
Eigen::MatrixXd null_space(const Eigen::Ref<const Eigen::MatrixXd> &a) {
  const Eigen::HouseholderQR<Eigen::MatrixXd> qr(a.transpose());
  const Eigen::MatrixXd q = qr.householderQ();
  return q.rightCols(a.cols() - a.rows());
}

// Whether a parameter value lies in the domain of the model, as checked by
// `validmu()` and `valideta()` of the corresponding family in R.
std::function<bool(const Eigen::Ref<const Eigen::MatrixXd> &,
                   const Eigen::Ref<const Eigen::VectorXd> &)>
set_valid_fn(const std::string method) {
  using valid_t = std::function<bool(const Eigen::Ref<const Eigen::MatrixXd> &,
                                     const Eigen::Ref<const Eigen::VectorXd> &)>;
  // linear predictor; the first two columns of x are the offset and y
  const auto eta = [](const Eigen::Ref<const Eigen::MatrixXd> &x,
                      const Eigen::Ref<const Eigen::VectorXd> &par) {
    const int p = static_cast<int>(x.cols()) - 2;
    return Eigen::VectorXd(x.rightCols(p) * par.head(p) + x.col(0));
  };
  // dispersion of quasi-Poisson models, the last element of par
  const auto phi_ok = [](const Eigen::Ref<const Eigen::MatrixXd> &x,
                         const Eigen::Ref<const Eigen::VectorXd> &par) {
    return par.size() == x.cols() - 1 ? par(par.size() - 1) > 0.0 : true;
  };
  const valid_t finite = [](const Eigen::Ref<const Eigen::MatrixXd> &,
                            const Eigen::Ref<const Eigen::VectorXd> &par) {
    return par.allFinite();
  };
  const valid_t inverse_link = [=](const Eigen::Ref<const Eigen::MatrixXd> &x,
                                   const Eigen::Ref<const Eigen::VectorXd> &par) {
    const Eigen::ArrayXd e = eta(x, par).array();
    return e.allFinite() && ((e > 0.0).all() || (e < 0.0).all());
  };
  const valid_t binomial_logit = [=](const Eigen::Ref<const Eigen::MatrixXd> &x,
                                     const Eigen::Ref<const Eigen::VectorXd> &par) {
    const Eigen::ArrayXd mu = logit_linkinv(eta(x, par));
    return mu.allFinite() && (mu > 0.0).all() && (mu < 1.0).all();
  };
  const valid_t binomial_probit = [=](const Eigen::Ref<const Eigen::MatrixXd> &x,
                                      const Eigen::Ref<const Eigen::VectorXd> &par) {
    const Eigen::ArrayXd mu = probit_linkinv(eta(x, par));
    return mu.allFinite() && (mu > 0.0).all() && (mu < 1.0).all();
  };
  const valid_t binomial_log = [=](const Eigen::Ref<const Eigen::MatrixXd> &x,
                                   const Eigen::Ref<const Eigen::VectorXd> &par) {
    const Eigen::ArrayXd mu = log_linkinv(eta(x, par));
    return mu.allFinite() && (mu > 0.0).all() && (mu < 1.0).all();
  };
  const valid_t poisson_log = [=](const Eigen::Ref<const Eigen::MatrixXd> &x,
                                  const Eigen::Ref<const Eigen::VectorXd> &par) {
    const Eigen::ArrayXd mu = log_linkinv(eta(x, par));
    return mu.allFinite() && (mu > 0.0).all() && phi_ok(x, par);
  };
  const valid_t positive_eta = [=](const Eigen::Ref<const Eigen::MatrixXd> &x,
                                   const Eigen::Ref<const Eigen::VectorXd> &par) {
    const Eigen::ArrayXd e = eta(x, par).array();
    return e.allFinite() && (e > 0.0).all() && phi_ok(x, par);
  };
  std::map<std::string, valid_t> valid_map{
      {{"mean", finite},
       {"sd", finite},
       {"lm", finite},
       {"gaussian_identity", finite},
       {"gaussian_log", finite},
       {"gaussian_inverse", inverse_link},
       {"binomial_logit", binomial_logit},
       {"binomial_probit", binomial_probit},
       {"binomial_log", binomial_log},
       {"poisson_log", poisson_log},
       {"poisson_identity", positive_eta},
       {"poisson_sqrt", positive_eta},
       {"quasipoisson_log", poisson_log},
       {"quasipoisson_identity", positive_eta},
       {"quasipoisson_sqrt", positive_eta}}};
  return valid_map[method];
}

Eigen::VectorXd proj(const Eigen::Ref<const Eigen::MatrixXd> &l,
                     const Eigen::Ref<const Eigen::VectorXd> &x) {
  return x - l.transpose() * ((l * l.transpose()).householderQr().solve(l * x));
}

// Minimum-norm least-squares solution of a * x = b by BDCSVD (thin U and V).
// Eigen >= 3.4.90 (including 5.x) takes the computation options as a template
// parameter and deprecates the runtime argument used by Eigen <= 3.4.
Eigen::VectorXd svd_solve(const Eigen::Ref<const Eigen::MatrixXd> &a,
                          const Eigen::Ref<const Eigen::VectorXd> &b) {
#if EIGEN_VERSION_AT_LEAST(3, 4, 90)
  return a.bdcSvd<Eigen::ComputeThinU | Eigen::ComputeThinV>().solve(b);
#else
  return a.bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(b);
#endif
}

Eigen::ArrayXd log_linkinv(const Eigen::Ref<const Eigen::VectorXd> &x) {
  return exp(x.array());
}

Eigen::ArrayXd logit_linkinv(const Eigen::Ref<const Eigen::VectorXd> &x) {
  return inverse(1.0 + exp(-x.array()));
}

Eigen::ArrayXd probit_linkinv(const Eigen::Ref<const Eigen::VectorXd> &x) {
  Eigen::ArrayXd out(x.size());
  for (int i = 0; i < x.size(); ++i) {
    out[i] = 0.5 * std::erfc(-x[i] * M_SQRT1_2);
  }
  return out;
}

Eigen::VectorXd mele_mean(const Eigen::Ref<const Eigen::MatrixXd> &x,
                          const Eigen::Ref<const Eigen::ArrayXd> &w) {
  if (w.size() == 0) {
    return x.colwise().mean();
  } else {
    return (w.matrix().transpose() * x) / x.rows();
  }
}

Eigen::VectorXd mele_sd(const Eigen::Ref<const Eigen::MatrixXd> &x,
                        const Eigen::Ref<const Eigen::ArrayXd> &w) {
  if (w.size() == 0) {
    return (x.colwise().mean()).array().sqrt();
  } else {
    return ((w.matrix().transpose() * x) / x.rows()).array().sqrt();
  }
}

Eigen::VectorXd mele_lm(const Eigen::Ref<const Eigen::MatrixXd> &x,
                        const Eigen::Ref<const Eigen::ArrayXd> &w) {
  const Eigen::VectorXd y = x.col(1) - x.col(0);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  if (w.size() == 0) {
    return xmat.colPivHouseholderQr().solve(y);
  } else {
    const Eigen::VectorXd wsqrt = w.sqrt().matrix();
    return (wsqrt.asDiagonal() * xmat)
        .colPivHouseholderQr()
        .solve(wsqrt.asDiagonal() * y);
  }
}

Eigen::MatrixXd g_mean(const Eigen::Ref<const Eigen::MatrixXd> &x,
                       const Eigen::Ref<const Eigen::VectorXd> &par) {
  return x.rowwise() - par.transpose();
}

Eigen::MatrixXd gr_nloglr_mean(const Eigen::Ref<const Eigen::VectorXd> &l,
                               const Eigen::Ref<const Eigen::MatrixXd> &g,
                               const Eigen::Ref<const Eigen::MatrixXd> & /* x */,
                               const Eigen::Ref<const Eigen::VectorXd> & /* par */,
                               const Eigen::Ref<const Eigen::ArrayXd> &w,
                               const bool weighted) {
  const Eigen::ArrayXd c = pseudo_dlog(l, g, w, weighted);
  return -c.sum() * Eigen::MatrixXd::Identity(l.size(), l.size());
}

Eigen::MatrixXd g_sd(const Eigen::Ref<const Eigen::MatrixXd> &x,
                     const Eigen::Ref<const Eigen::VectorXd> &par) {
  return x.rowwise() - par.array().square().matrix().transpose();
}

Eigen::MatrixXd gr_nloglr_sd(const Eigen::Ref<const Eigen::VectorXd> &l,
                             const Eigen::Ref<const Eigen::MatrixXd> &g,
                             const Eigen::Ref<const Eigen::MatrixXd> & /* x */,
                             const Eigen::Ref<const Eigen::VectorXd> &par,
                             const Eigen::Ref<const Eigen::ArrayXd> &w,
                             const bool weighted) {
  const Eigen::ArrayXd c = pseudo_dlog(l, g, w, weighted);
  return Eigen::MatrixXd::Constant(1, 1, -2.0 * c.sum() * par(0));
}

Eigen::MatrixXd g_lm(const Eigen::Ref<const Eigen::MatrixXd> &x,
                     const Eigen::Ref<const Eigen::VectorXd> &par) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  return xmat.array().colwise() * (y - (xmat * par + s).array());
}

Eigen::MatrixXd gr_nloglr_lm(const Eigen::Ref<const Eigen::VectorXd> &l,
                             const Eigen::Ref<const Eigen::MatrixXd> &g,
                             const Eigen::Ref<const Eigen::MatrixXd> &x,
                             const Eigen::Ref<const Eigen::VectorXd> & /* par */,
                             const Eigen::Ref<const Eigen::ArrayXd> &w,
                             const bool weighted) {
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  const Eigen::ArrayXd c = pseudo_dlog(l, g, w, weighted);
  return -(xmat.transpose() * (xmat.array().colwise() * c).matrix());
}

Eigen::MatrixXd g_gauss_log(const Eigen::Ref<const Eigen::MatrixXd> &x,
                            const Eigen::Ref<const Eigen::VectorXd> &par) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  return xmat.array().colwise() *
         ((y - log_linkinv(xmat * par + s)) * log_linkinv(xmat * par + s));
}

Eigen::MatrixXd
gr_nloglr_gauss_log(const Eigen::Ref<const Eigen::VectorXd> &l,
                    const Eigen::Ref<const Eigen::MatrixXd> &g,
                    const Eigen::Ref<const Eigen::MatrixXd> &x,
                    const Eigen::Ref<const Eigen::VectorXd> &par,
                    const Eigen::Ref<const Eigen::ArrayXd> &w,
                    const bool weighted) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  Eigen::ArrayXd c = y * log_linkinv(xmat * par + s) -
                     2.0 * log_linkinv(2.0 * (xmat * par + s));
  c *= pseudo_dlog(l, g, w, weighted);
  return xmat.transpose() * (xmat.array().colwise() * c).matrix();
}

Eigen::MatrixXd g_gauss_inverse(const Eigen::Ref<const Eigen::MatrixXd> &x,
                                const Eigen::Ref<const Eigen::VectorXd> &par) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  return xmat.array().colwise() *
         (-(y - inverse(DBL_EPSILON + (xmat * par + s).array())) *
          (DBL_EPSILON + (xmat * par + s).array()).pow(-2));
}

Eigen::MatrixXd
gr_nloglr_gauss_inverse(const Eigen::Ref<const Eigen::VectorXd> &l,
                        const Eigen::Ref<const Eigen::MatrixXd> &g,
                        const Eigen::Ref<const Eigen::MatrixXd> &x,
                        const Eigen::Ref<const Eigen::VectorXd> &par,
                        const Eigen::Ref<const Eigen::ArrayXd> &w,
                        const bool weighted) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  Eigen::ArrayXd c =
      (DBL_EPSILON + (xmat * par + s).array()).pow(-3) *
      (2.0 * y - 3.0 * inverse(DBL_EPSILON + (xmat * par + s).array()));
  c *= pseudo_dlog(l, g, w, weighted);
  return xmat.transpose() * (xmat.array().colwise() * c).matrix();
}

Eigen::MatrixXd g_bin_logit(const Eigen::Ref<const Eigen::MatrixXd> &x,
                            const Eigen::Ref<const Eigen::VectorXd> &par) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  return xmat.array().colwise() * (y - logit_linkinv(xmat * par + s));
}

Eigen::MatrixXd
gr_nloglr_bin_logit(const Eigen::Ref<const Eigen::VectorXd> &l,
                    const Eigen::Ref<const Eigen::MatrixXd> &g,
                    const Eigen::Ref<const Eigen::MatrixXd> &x,
                    const Eigen::Ref<const Eigen::VectorXd> &par,
                    const Eigen::Ref<const Eigen::ArrayXd> &w,
                    const bool weighted) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  Eigen::ArrayXd c =
      -logit_linkinv(xmat * par + s) * (1.0 - logit_linkinv(xmat * par + s));
  c *= pseudo_dlog(l, g, w, weighted);
  return xmat.transpose() * (xmat.array().colwise() * c).matrix();
}

Eigen::MatrixXd g_bin_probit(const Eigen::Ref<const Eigen::MatrixXd> &x,
                             const Eigen::Ref<const Eigen::VectorXd> &par) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  const Eigen::ArrayXd c =
      inverse(DBL_EPSILON + probit_linkinv(xmat * par + s) *
                                (1.0 - probit_linkinv(xmat * par + s)));
  const Eigen::ArrayXd phi = 0.5 * M_SQRT1_2 * M_2_SQRTPI *
                             exp(-0.5 * (xmat * par + s).array().square());
  return xmat.array().colwise() *
         (c * (y - probit_linkinv(xmat * par + s)) * phi);
}

Eigen::MatrixXd
gr_nloglr_bin_probit(const Eigen::Ref<const Eigen::VectorXd> &l,
                     const Eigen::Ref<const Eigen::MatrixXd> &g,
                     const Eigen::Ref<const Eigen::MatrixXd> &x,
                     const Eigen::Ref<const Eigen::VectorXd> &par,
                     const Eigen::Ref<const Eigen::ArrayXd> &w,
                     const bool weighted) {
  const Eigen::VectorXd o = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  const Eigen::ArrayXd phi = 0.5 * M_SQRT1_2 * M_2_SQRTPI *
                             exp(-0.5 * (xmat * par + o).array().square());
  const Eigen::ArrayXd dphi = -0.5 * M_SQRT1_2 * M_2_SQRTPI *
                              exp(-0.5 * (xmat * par + o).array().square()) *
                              (xmat * par + o).array();
  const Eigen::ArrayXd s = (y - probit_linkinv(xmat * par + o)) * phi;
  const Eigen::ArrayXd t =
      DBL_EPSILON +
      probit_linkinv(xmat * par + o) * (1.0 - probit_linkinv(xmat * par + o));
  const Eigen::ArrayXd ds =
      -phi.square() + (y - probit_linkinv(xmat * par + o)) * dphi;
  const Eigen::ArrayXd dt = phi * (1.0 - 2.0 * probit_linkinv(xmat * par + o));
  Eigen::ArrayXd c = t.pow(-2) * (ds * t - s * dt);
  c *= pseudo_dlog(l, g, w, weighted);
  return xmat.transpose() * (xmat.array().colwise() * c).matrix();
}

Eigen::MatrixXd g_bin_log(const Eigen::Ref<const Eigen::MatrixXd> &x,
                          const Eigen::Ref<const Eigen::VectorXd> &par) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  return xmat.array().colwise() *
         ((inverse(DBL_EPSILON + 1.0 - log_linkinv(xmat * par + s))) *
          (y - log_linkinv(xmat * par + s)));
}

Eigen::MatrixXd gr_nloglr_bin_log(const Eigen::Ref<const Eigen::VectorXd> &l,
                                  const Eigen::Ref<const Eigen::MatrixXd> &g,
                                  const Eigen::Ref<const Eigen::MatrixXd> &x,
                                  const Eigen::Ref<const Eigen::VectorXd> &par,
                                  const Eigen::Ref<const Eigen::ArrayXd> &w,
                                  const bool weighted) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  Eigen::ArrayXd c = (DBL_EPSILON + 1.0 - log_linkinv(xmat * par + s)).pow(-2) *
                     log_linkinv(xmat * par + s) * (y - 1.0);
  c *= pseudo_dlog(l, g, w, weighted);
  return xmat.transpose() * (xmat.array().colwise() * c).matrix();
}

Eigen::MatrixXd g_poi_log(const Eigen::Ref<const Eigen::MatrixXd> &x,
                          const Eigen::Ref<const Eigen::VectorXd> &par) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  return xmat.array().colwise() * (y - log_linkinv(xmat * par + s));
}

Eigen::MatrixXd gr_nloglr_poi_log(const Eigen::Ref<const Eigen::VectorXd> &l,
                                  const Eigen::Ref<const Eigen::MatrixXd> &g,
                                  const Eigen::Ref<const Eigen::MatrixXd> &x,
                                  const Eigen::Ref<const Eigen::VectorXd> &par,
                                  const Eigen::Ref<const Eigen::ArrayXd> &w,
                                  const bool weighted) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  Eigen::ArrayXd c = -log_linkinv(xmat * par + s);
  c *= pseudo_dlog(l, g, w, weighted);
  return xmat.transpose() * (xmat.array().colwise() * c).matrix();
}

Eigen::MatrixXd g_poi_identity(const Eigen::Ref<const Eigen::MatrixXd> &x,
                               const Eigen::Ref<const Eigen::VectorXd> &par) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  return xmat.array().colwise() *
         (y * inverse(DBL_EPSILON + (xmat * par + s).array()) - 1.0);
}

Eigen::MatrixXd
gr_nloglr_poi_identity(const Eigen::Ref<const Eigen::VectorXd> &l,
                       const Eigen::Ref<const Eigen::MatrixXd> &g,
                       const Eigen::Ref<const Eigen::MatrixXd> &x,
                       const Eigen::Ref<const Eigen::VectorXd> &par,
                       const Eigen::Ref<const Eigen::ArrayXd> &w,
                       const bool weighted) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  Eigen::ArrayXd c = -y * (DBL_EPSILON + (xmat * par + s).array()).pow(-2);
  c *= pseudo_dlog(l, g, w, weighted);
  return xmat.transpose() * (xmat.array().colwise() * c).matrix();
}

Eigen::MatrixXd g_poi_sqrt(const Eigen::Ref<const Eigen::MatrixXd> &x,
                           const Eigen::Ref<const Eigen::VectorXd> &par) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  return xmat.array().colwise() *
         (2.0 * y * inverse(DBL_EPSILON + (xmat * par + s).array()) -
          2.0 * (xmat * par + s).array());
}

Eigen::MatrixXd gr_nloglr_poi_sqrt(const Eigen::Ref<const Eigen::VectorXd> &l,
                                   const Eigen::Ref<const Eigen::MatrixXd> &g,
                                   const Eigen::Ref<const Eigen::MatrixXd> &x,
                                   const Eigen::Ref<const Eigen::VectorXd> &par,
                                   const Eigen::Ref<const Eigen::ArrayXd> &w,
                                   const bool weighted) {
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  Eigen::ArrayXd c =
      -2.0 * y * (DBL_EPSILON + (xmat * par + s).array()).pow(-2) - 2.0;
  c *= pseudo_dlog(l, g, w, weighted);
  return xmat.transpose() * (xmat.array().colwise() * c).matrix();
}

Eigen::MatrixXd g_qpoi_log(const Eigen::Ref<const Eigen::MatrixXd> &x,
                           const Eigen::Ref<const Eigen::VectorXd> &par) {
  const int p = x.cols() - 2;
  const Eigen::VectorXd beta = par.head(p);
  const double phi = par(p);
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  Eigen::MatrixXd out(x.rows(), p + 1);
  out.leftCols(p) = (1.0 / phi) * (xmat.array().colwise() *
                                   (y - log_linkinv(xmat * beta + s)));
  out.col(p) = inverse(phi * phi * log_linkinv(xmat * beta + s)) *
                   square(y - log_linkinv(xmat * beta + s)) -
               1.0 / phi;
  return out;
}

Eigen::MatrixXd gr_nloglr_qpoi_log(const Eigen::Ref<const Eigen::VectorXd> &l,
                                   const Eigen::Ref<const Eigen::MatrixXd> &g,
                                   const Eigen::Ref<const Eigen::MatrixXd> &x,
                                   const Eigen::Ref<const Eigen::VectorXd> &par,
                                   const Eigen::Ref<const Eigen::ArrayXd> &w,
                                   const bool weighted) {
  const int p = x.cols() - 2;
  const Eigen::VectorXd beta = par.head(p);
  const double phi = par(p);
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  const Eigen::ArrayXd c = pseudo_dlog(l, g, w, weighted);
  const Eigen::ArrayXd c2 =
      -std::pow(phi, -2) * (c * (2.0 * (y - log_linkinv(xmat * beta + s)) +
                                 (log_linkinv(-xmat * beta - s)) *
                                     square(y - log_linkinv(xmat * beta + s))));
  Eigen::MatrixXd out(p + 1, p + 1);
  out.topLeftCorner(p, p) =
      -(xmat.transpose() *
        (xmat.array().colwise() *
         (std::pow(phi, -1) * c * log_linkinv(xmat * beta + s)))
            .matrix());
  out.topRightCorner(p, 1) =
      -std::pow(phi, -2) *
      (xmat.array().colwise() * (c * (y - log_linkinv(xmat * beta + s))))
          .colwise()
          .sum()
          .transpose();
  out.bottomLeftCorner(1, p) = (xmat.array().colwise() * c2).colwise().sum();
  out(p, p) = (c * ((-2.0 * std::pow(phi, -3) * log_linkinv(-xmat * beta - s) *
                     square(y - log_linkinv(xmat * beta + s))) +
                    std::pow(phi, -2)))
                  .sum();
  return out;
}

Eigen::MatrixXd g_qpoi_identity(const Eigen::Ref<const Eigen::MatrixXd> &x,
                                const Eigen::Ref<const Eigen::VectorXd> &par) {
  const int p = x.cols() - 2;
  const Eigen::VectorXd beta = par.head(p);
  const double phi = par(p);
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  Eigen::MatrixXd out(x.rows(), p + 1);
  out.leftCols(p) =
      (1.0 / phi) *
      (xmat.array().colwise() *
       (y * inverse(DBL_EPSILON + (xmat * beta + s).array()) - 1.0));
  out.col(p) = std::pow(phi, -2) *
                   inverse(DBL_EPSILON + (xmat * beta + s).array()) *
                   square(y - (xmat * beta + s).array()) -
               1.0 / phi;
  return out;
}

Eigen::MatrixXd
gr_nloglr_qpoi_identity(const Eigen::Ref<const Eigen::VectorXd> &l,
                        const Eigen::Ref<const Eigen::MatrixXd> &g,
                        const Eigen::Ref<const Eigen::MatrixXd> &x,
                        const Eigen::Ref<const Eigen::VectorXd> &par,
                        const Eigen::Ref<const Eigen::ArrayXd> &w,
                        const bool weighted) {
  const int p = x.cols() - 2;
  const Eigen::VectorXd beta = par.head(p);
  const double phi = par(p);
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  const Eigen::ArrayXd c = pseudo_dlog(l, g, w, weighted);
  Eigen::MatrixXd out(p + 1, p + 1);
  out.topLeftCorner(p, p) = -(
      xmat.transpose() * (xmat.array().colwise() *
                          (std::pow(phi, -1) * c * y *
                           ((DBL_EPSILON + (xmat * beta + s).array()).pow(-2))))
                             .matrix());
  out.topRightCorner(p, 1) =
      -std::pow(phi, -2) *
      (xmat.array().colwise() *
       (c * (y * inverse(DBL_EPSILON + (xmat * beta + s).array()) - 1.0)))
          .colwise()
          .sum()
          .transpose();
  out.bottomLeftCorner(1, p) =
      -std::pow(phi, -2) *
      (xmat.array().colwise() *
       (c *
        (square(y) * (DBL_EPSILON + (xmat * beta + s).array()).pow(-2) - 1.0)))
          .colwise()
          .sum();
  out(p, p) = (c * ((-2.0 * std::pow(phi, -3) *
                     inverse(DBL_EPSILON + (xmat * beta + s).array()) *
                     square(y - (xmat * beta + s).array())) +
                    std::pow(phi, -2)))
                  .sum();
  return out;
}

Eigen::MatrixXd g_qpoi_sqrt(const Eigen::Ref<const Eigen::MatrixXd> &x,
                            const Eigen::Ref<const Eigen::VectorXd> &par) {
  // The first two columns of x are the offset and y
  const int p = x.cols() - 2;
  // The last element of par is the dispersion
  const Eigen::VectorXd beta = par.head(p);
  const double phi = par(p);
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  Eigen::MatrixXd out(x.rows(), p + 1);
  out.leftCols(p) =
      xmat.array().colwise() *
      ((2.0 / phi) * (y * inverse(DBL_EPSILON + (xmat * beta + s).array()) -
                      (xmat * beta + s).array()));
  out.col(p) = std::pow(phi, -2) *
                   ((DBL_EPSILON + (xmat * beta + s).array()).pow(-2)) *
                   square(y - (xmat * beta + s).array().pow(2)) -
               1.0 / phi;
  return out;
}

Eigen::MatrixXd
gr_nloglr_qpoi_sqrt(const Eigen::Ref<const Eigen::VectorXd> &l,
                    const Eigen::Ref<const Eigen::MatrixXd> &g,
                    const Eigen::Ref<const Eigen::MatrixXd> &x,
                    const Eigen::Ref<const Eigen::VectorXd> &par,
                    const Eigen::Ref<const Eigen::ArrayXd> &w,
                    const bool weighted) {
  // The first two columns of x are the offset and y
  const int p = x.cols() - 2;
  // The last element of par is the dispersion
  const Eigen::VectorXd beta = par.head(p);
  const double phi = par(p);
  const Eigen::VectorXd s = x.col(0);
  const Eigen::ArrayXd y = x.col(1);
  const Eigen::MatrixXd xmat = x.rightCols(x.cols() - 2);
  const Eigen::ArrayXd c = pseudo_dlog(l, g, w, weighted);
  Eigen::MatrixXd out(p + 1, p + 1);
  out.topLeftCorner(p, p) =
      -2.0 * std::pow(phi, -1) *
      (xmat.transpose() *
       (xmat.array().colwise() *
        (c * (y * (DBL_EPSILON + (xmat * beta + s).array()).pow(-2) + 1.0)))
           .matrix());
  out.topRightCorner(p, 1) =
      -2.0 * std::pow(phi, -2) *
      (xmat.array().colwise() *
       (c * inverse(DBL_EPSILON + (xmat * beta + s).array()) *
        (y - (xmat * beta + s).array().square())))
          .colwise()
          .sum()
          .transpose();
  out.bottomLeftCorner(1, p) =
      -2.0 * std::pow(phi, -2) *
      (xmat.array().colwise() *
       (c * inverse(DBL_EPSILON + (xmat * beta + s).array()) *
        (y - (xmat * beta + s).array().square()) *
        ((DBL_EPSILON + (xmat * beta + s).array()).pow(-2) *
             (y - (xmat * beta + s).array().square()) +
         2.0)))
          .colwise()
          .sum();
  out(p, p) = (c * ((-2.0 * std::pow(phi, -3) *
                     (DBL_EPSILON + (xmat * beta + s).array()).pow(-2) *
                     square(y - (xmat * beta + s).array().square())) +
                    std::pow(phi, -2)))
                  .sum();
  return out;
}
