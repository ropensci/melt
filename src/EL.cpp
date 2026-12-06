#include "EL.h"
#include "helpers.h"
#include <RcppEigen.h>
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <functional>
#include <map>
#include <string>
#include <utility>

/* EL class (evaluation) */
EL::EL(const std::string method,
       const Eigen::Ref<const Eigen::VectorXd> &par0,
       const Eigen::Ref<const Eigen::MatrixXd> &x,
       const int maxit_l,
       const double tol_l,
       const double th,
       const Eigen::Ref<const Eigen::ArrayXd> &wt)
    : maxit_l{maxit_l},
      tol_l{tol_l},
      th{th},
      n{static_cast<int>(x.rows())},
      g_fn{::set_g_fn(method)},
      par{par0},
      l{Eigen::VectorXd::Zero(par0.size())},
      mele_fn{set_mele_fn(method)},
      w{wt},
      g{g_fn(x, par)}
{
  set_el(g, wt);
}

EL::EL(const Eigen::Ref<const Eigen::MatrixXd> &g,
       const int maxit_l,
       const double tol_l,
       const double th,
       const Eigen::Ref<const Eigen::ArrayXd> &wt)
    : maxit_l{maxit_l},
      tol_l{tol_l},
      th{th},
      n{static_cast<int>(g.rows())},
      g_fn{},
      par{},
      l{Eigen::VectorXd::Zero(g.cols())},
      mele_fn{},
      w{wt},
      g{g}
{
  set_el(g, wt);
}

std::function<Eigen::VectorXd(const Eigen::Ref<const Eigen::MatrixXd> &,
                              const Eigen::Ref<const Eigen::ArrayXd> &)>
EL::set_mele_fn(const std::string method)
{
  std::map<std::string, std::function<Eigen::VectorXd(
                            const Eigen::Ref<const Eigen::MatrixXd> &,
                            const Eigen::Ref<const Eigen::ArrayXd> &)>>
      mele_map{{{"mean", mele_mean},
                {"sd", mele_sd},
                {"lm", mele_lm}}};
  return mele_map[method];
}

void EL::set_el(const Eigen::Ref<const Eigen::MatrixXd> &g,
                const Eigen::Ref<const Eigen::ArrayXd> &w)
{
  // maximization
  while (!conv && iter != maxit_l && nllr <= th)
  {
    // pseudo log
    const PseudoLog pl(Eigen::VectorXd::Ones(n) + g * l, w);
    // J matrix
    const Eigen::MatrixXd J = g.array().colwise() * pl.sqrt_neg_d2plog;
    // propose new lambda by NR method with least square
    Eigen::VectorXd step = J.householderQr().solve(
        (pl.dplog / pl.sqrt_neg_d2plog).matrix());
    // update function value
    nllr = PseudoLog::sum(Eigen::VectorXd::Ones(n) + g * (l + step), w);
    // single step halving if the function value decreased
    if (nllr < pl.plog_sum)
    {
      step /= 2;
      nllr = PseudoLog::sum(Eigen::VectorXd::Ones(n) + g * (l + step), w);
    }
    // convergence check
    if (step.norm() < tol_l * l.norm() + tol_l * tol_l)
    {
      conv = true;
    }
    ++iter;
    // update lambda
    l += step;
  }
}

Eigen::ArrayXd EL::logp_g(const Eigen::Ref<const Eigen::MatrixXd> &g) const
{
  if (w.size() == 0)
  {
    return -std::log(n) - PseudoLog::plog(Eigen::VectorXd::Ones(n) + g * l);
  }
  else
  {
    return log(w) - std::log(n) -
           PseudoLog::plog(Eigen::VectorXd::Ones(n) + g * l, w);
  }
}

Eigen::ArrayXd EL::logp(const Eigen::Ref<const Eigen::MatrixXd> &x) const
{
  if (w.size() == 0)
  {
    return -std::log(n) -
           PseudoLog::plog(Eigen::VectorXd::Ones(n) + g_fn(x, par) * l);
  }
  else
  {
    return log(w) - std::log(n) -
           PseudoLog::plog(Eigen::VectorXd::Ones(n) + g_fn(x, par) * l, w);
  }
}

double EL::loglik() const
{
  if (w.size() == 0)
  {
    return -nllr - n * std::log(n);
  }
  else
  {
    return -nllr - (w * (std::log(n) - log(w))).sum();
  }
}


/* CEL class (minimization) */
CEL::CEL(const std::string method,
         const Eigen::Ref<const Eigen::VectorXd> &par0,
         const Eigen::Ref<const Eigen::MatrixXd> &x,
         const Eigen::Ref<const Eigen::MatrixXd> &lhs,
         const Eigen::Ref<const Eigen::VectorXd> &rhs,
         const int maxit,
         const int maxit_l,
         const double tol,
         const double tol_l,
         const double step,
         const double th,
         const Eigen::Ref<const Eigen::ArrayXd> &wt)
    : gamma{step},
      n{static_cast<int>(x.rows())},
      weighted{wt.size() != 0},
      g_fn{::set_g_fn(method)},
      gr_fn{CEL::set_gr_fn(method)}
{
  const Eigen::VectorXd one = Eigen::VectorXd::Ones(n);
  // orthonormal basis of the null space of lhs
  const Eigen::MatrixXd z = null_space(lhs);
  // parameter values outside the domain of the model are rejected, unless par0
  // is outside the domain itself
  const auto valid_fn = ::set_valid_fn(method);
  const bool check = valid_fn(x, par0);
  const auto valid = [&](const Eigen::Ref<const Eigen::VectorXd> &p) {
    return !check || valid_fn(x, p);
  };
  // function value (-logLR) at p, with the estimating function and lambda
  const auto evaluate = [&](const Eigen::Ref<const Eigen::VectorXd> &p,
                            Eigen::MatrixXd &gp, Eigen::VectorXd &lp) {
    gp = g_fn(x, p);
    lp = EL(gp, maxit_l, tol_l, th, wt).l;
    return PseudoLog::sum(one + gp * lp, wt);
  };
  // gradient gr and a factor c with c' c the Gauss-Newton approximation of the
  // Hessian of the function value
  const auto gn_factor = [&](const Eigen::Ref<const Eigen::VectorXd> &p,
                             const Eigen::Ref<const Eigen::MatrixXd> &gp,
                             const Eigen::Ref<const Eigen::VectorXd> &lp,
                             Eigen::VectorXd &gr) {
    const Eigen::MatrixXd b = gr_fn(lp, gp, x, p, wt, weighted);
    gr = b.transpose() * lp;
    const PseudoLog pl(one + gp * lp, wt);
    const Eigen::MatrixXd gs = gp.array().colwise() * pl.sqrt_neg_d2plog;
    const Eigen::HouseholderQR<Eigen::MatrixXd> qr(gs);
    const Eigen::MatrixXd r =
        qr.matrixQR().topRows(gs.cols()).triangularView<Eigen::Upper>();
    return Eigen::MatrixXd(
        r.transpose().triangularView<Eigen::Lower>().solve(b));
  };

  // nothing to minimize if lhs has full column rank
  if (z.cols() == 0)
  {
    par = svd_solve(lhs, rhs);
    Eigen::MatrixXd g;
    nllr = evaluate(par, g, l);
    conv = true;
    return;
  }

  // Gauss-Newton iterations with backtracking line search in the null space
  // of lhs, starting from a point that satisfies the constraint
  enum class Status
  {
    converged,
    failed,
    exhausted,
    exceeded
  };
  int budget = maxit;
  const auto minimize = [&](Eigen::VectorXd &p, Eigen::MatrixXd &gp,
                            Eigen::VectorXd &lp, double &f, const bool final) {
    // intermediate points on the path need not be accurate
    const double tol_k = final ? tol : std::max(tol, 1e-02);
    // The Gauss-Newton matrix h omits the curvature that comes from the
    // second derivatives of the estimating function and from lambda. The
    // omitted part is learned with BFGS (secant) updates of a correction to h,
    // as in structured quasi-Newton methods.
    Eigen::MatrixXd h_prev;
    Eigen::MatrixXd m_prev;
    Eigen::VectorXd zgr_prev;
    Eigen::VectorXd s_prev;
    bool update = false;
    while (true)
    {
      Eigen::VectorXd gr;
      const Eigen::MatrixXd cz = gn_factor(p, gp, lp, gr) * z;
      const Eigen::VectorXd zgr = z.transpose() * gr;
      const Eigen::MatrixXd h = cz.transpose() * cz;
      Eigen::MatrixXd m = h;
      if (update && h.allFinite())
      {
        m += m_prev - h_prev;
        const Eigen::VectorXd y = zgr - zgr_prev;
        const double sy = s_prev.dot(y);
        const Eigen::VectorXd ms = m * s_prev;
        const double sms = s_prev.dot(ms);
        if (sy > 1e-12 * s_prev.norm() * y.norm() && sms > 0.0)
        {
          m += (y * y.transpose()) / sy - (ms * ms.transpose()) / sms;
        }
      }
      Eigen::LLT<Eigen::MatrixXd> llt(m);
      if (!(m.allFinite() && llt.info() == Eigen::Success))
      {
        m = h;
        llt.compute(m);
      }
      Eigen::VectorXd d;
      Eigen::VectorXd u;
      double decrement = -1.0;
      if (m.allFinite() && llt.info() == Eigen::Success)
      {
        u = -llt.solve(zgr);
        if (u.allFinite())
        {
          d = z * u;
          decrement = -zgr.dot(u);
        }
      }
      // convergence check: a decrement below tol is followed by one last full
      // step, which also makes the parameter accurate
      bool last = false;
      if (decrement >= 0.0)
      {
        if (decrement <= 1e-14 * (1.0 + f))
        {
          return Status::converged;
        }
        if (!final && decrement < tol_k)
        {
          return Status::converged;
        }
        last = decrement < tol_k;
      }
      else
      {
        // projected gradient if the Gauss-Newton direction is not available
        if (zgr.norm() < tol_k)
        {
          return Status::converged;
        }
        d = -gamma * (z * zgr);
        u = -gamma * zgr;
      }
      if (budget <= 0)
      {
        return Status::exhausted;
      }
      // backtracking line search with the Armijo condition
      const double slope = gr.dot(d);
      double alpha = 1.0;
      bool accepted = false;
      Eigen::VectorXd p_tmp;
      Eigen::MatrixXd g_tmp;
      Eigen::VectorXd l_tmp;
      double f_tmp = f;
      while (alpha >= DBL_EPSILON)
      {
        p_tmp = p + alpha * d;
        if (valid(p_tmp))
        {
          f_tmp = evaluate(p_tmp, g_tmp, l_tmp);
          if (std::isfinite(f_tmp) && f_tmp >= 0.0 && f_tmp < f &&
              f_tmp <= f + 1e-04 * alpha * slope)
          {
            accepted = true;
            break;
          }
        }
        alpha /= 2.0;
      }
      if (!accepted)
      {
        return last ? Status::converged : Status::failed;
      }
      const double s = alpha * d.norm();
      p = std::move(p_tmp);
      gp = std::move(g_tmp);
      lp = std::move(l_tmp);
      f = f_tmp;
      ++iter;
      --budget;
      if (decrement >= 0.0 &&
          (last || (alpha == 1.0 && s < tol * (p.norm() + tol))))
      {
        return Status::converged;
      }
      update = decrement >= 0.0;
      h_prev = h;
      m_prev = m;
      zgr_prev = zgr;
      s_prev = alpha * u;
    }
  };

  /// minimization ///
  // The constraint is imposed gradually along the path from lhs * par0 to rhs.
  // Each stage moves to the next point on the path with a Gauss-Newton
  // predictor and then minimizes. A stage that fails is retried with a smaller
  // step along the path. The iteration stops when the value that the quadratic
  // model predicts for rhs exceeds the threshold (four times the threshold at
  // par0, where the prediction is less reliable).
  Eigen::VectorXd pc = par0;
  Eigen::MatrixXd gc;
  Eigen::VectorXd lc;
  double fc = evaluate(pc, gc, lc);
  const Eigen::VectorXd r0 = lhs * par0;
  // quadratic model at pc
  Eigen::VectorXd grc;
  Eigen::MatrixXd cc;
  Eigen::MatrixXd czc;
  bool model_ok = false;
  const auto set_model = [&]() {
    cc = gn_factor(pc, gc, lc, grc);
    czc = cc * z;
    model_ok = cc.allFinite() &&
               Eigen::LLT<Eigen::MatrixXd>(czc.transpose() * czc).info() ==
                   Eigen::Success;
  };
  // predictor from pc to the constraint lhs * p = r, and the model value there
  const auto predict = [&](const Eigen::Ref<const Eigen::VectorXd> &r,
                           double &f_model) {
    const Eigen::VectorXd dp = svd_solve(lhs, r - lhs * pc);
    Eigen::VectorXd step_p = dp;
    f_model = NAN;
    if (model_ok)
    {
      const Eigen::VectorXd u =
          -(czc.transpose() * czc)
               .llt()
               .solve(z.transpose() * grc + czc.transpose() * (cc * dp));
      if (u.allFinite())
      {
        const Eigen::VectorXd step_u = dp + z * u;
        f_model = fc + grc.dot(step_u) + 0.5 * (cc * step_u).squaredNorm();
        if (valid(pc + step_u))
        {
          step_p = step_u;
        }
      }
    }
    return Eigen::VectorXd(pc + step_p);
  };
  set_model();
  double t = 0.0;
  double dt = 1.0;
  Status status = Status::failed;
  for (int stage = 0; stage < 1000; ++stage)
  {
    double f_model = NAN;
    predict(rhs, f_model);
    if (std::isfinite(f_model) && f_model > (t > 0.0 ? 1.0 : 4.0) * th)
    {
      status = Status::exceeded;
      break;
    }
    const double t_new = std::min(1.0, t + dt);
    const Eigen::VectorXd r_new =
        t_new >= 1.0 ? Eigen::VectorXd(rhs)
                     : Eigen::VectorXd(r0 + t_new * (rhs - r0));
    Eigen::VectorXd ps = predict(r_new, f_model);
    Eigen::MatrixXd gs;
    Eigen::VectorXd ls;
    double fs = 0.0;
    status = Status::failed;
    if (valid(ps))
    {
      fs = evaluate(ps, gs, ls);
      if (std::isfinite(fs) && fs <= th)
      {
        status = minimize(ps, gs, ls, fs, t_new >= 1.0);
      }
      else if (fs > th && dt < 1.0 / 1024.0)
      {
        status = Status::exceeded;
      }
    }
    if (status == Status::converged)
    {
      pc = std::move(ps);
      gc = std::move(gs);
      lc = std::move(ls);
      fc = fs;
      t = t_new;
      if (t >= 1.0)
      {
        break;
      }
      set_model();
      dt *= 2.0;
    }
    else if (status == Status::failed && dt >= 1.0 / 1024.0)
    {
      dt /= 2.0;
    }
    else
    {
      // stop following the path: the value exceeds the threshold, the
      // iterations are exhausted, or the step along the path is too small
      break;
    }
  }
  if (status == Status::converged)
  {
    par = std::move(pc);
    l = std::move(lc);
    nllr = fc;
    conv = true;
  }
  else
  {
    // final attempt from the last point on the path that was reached
    double f_model = NAN;
    par = predict(rhs, f_model);
    if (!valid(par))
    {
      par = pc + svd_solve(lhs, rhs - lhs * pc);
    }
    Eigen::MatrixXd g;
    nllr = evaluate(par, g, l);
    if (std::isfinite(nllr) && nllr <= th && status == Status::failed)
    {
      conv = minimize(par, g, l, nllr, true) == Status::converged;
    }
  }
  // The result must not be worse than the projection of par0 onto the
  // constraint; this can happen when the minimum is outside the convex hull.
  const Eigen::VectorXd pp = proj(lhs, par0) + svd_solve(lhs, rhs);
  if (valid(pp))
  {
    Eigen::MatrixXd gp;
    Eigen::VectorXd lp;
    double fp = evaluate(pp, gp, lp);
    if (std::isfinite(fp) && (!std::isfinite(nllr) || fp < nllr))
    {
      Eigen::VectorXd p = pp;
      budget = maxit;
      const bool conv_p =
          fp <= th && minimize(p, gp, lp, fp, true) == Status::converged;
      par = std::move(p);
      l = std::move(lp);
      nllr = fp;
      conv = conv_p;
    }
  }
}

std::function<Eigen::MatrixXd(const Eigen::Ref<const Eigen::VectorXd> &,
                              const Eigen::Ref<const Eigen::MatrixXd> &,
                              const Eigen::Ref<const Eigen::MatrixXd> &,
                              const Eigen::Ref<const Eigen::VectorXd> &,
                              const Eigen::Ref<const Eigen::ArrayXd> &,
                              const bool)>
CEL::set_gr_fn(const std::string method)
{
  std::map<std::string, std::function<Eigen::MatrixXd(
                            const Eigen::Ref<const Eigen::VectorXd> &,
                            const Eigen::Ref<const Eigen::MatrixXd> &,
                            const Eigen::Ref<const Eigen::MatrixXd> &,
                            const Eigen::Ref<const Eigen::VectorXd> &,
                            const Eigen::Ref<const Eigen::ArrayXd> &,
                            const bool)>>
      gr_map{
          {{"mean", gr_nloglr_mean},
           {"sd", gr_nloglr_sd},
           {"lm", gr_nloglr_lm},
           {"gaussian_identity", gr_nloglr_lm},
           {"gaussian_log", gr_nloglr_gauss_log},
           {"gaussian_inverse", gr_nloglr_gauss_inverse},
           {"binomial_logit", gr_nloglr_bin_logit},
           {"binomial_probit", gr_nloglr_bin_probit},
           {"binomial_log", gr_nloglr_bin_log},
           {"poisson_log", gr_nloglr_poi_log},
           {"poisson_identity", gr_nloglr_poi_identity},
           {"poisson_sqrt", gr_nloglr_poi_sqrt},
           {"quasipoisson_log", gr_nloglr_qpoi_log},
           {"quasipoisson_identity", gr_nloglr_qpoi_identity},
           {"quasipoisson_sqrt", gr_nloglr_qpoi_sqrt}}};
  return gr_map[method];
}

Eigen::ArrayXd CEL::logp(const Eigen::Ref<const Eigen::MatrixXd> &x,
                         const Eigen::Ref<const Eigen::ArrayXd> &wt) const
{
  if (weighted)
  {
    return log(wt) - std::log(n) -
           PseudoLog::plog(Eigen::VectorXd::Ones(n) + g_fn(x, par) * l, wt);
  }
  else
  {
    return -std::log(n) -
           PseudoLog::plog(Eigen::VectorXd::Ones(n) + g_fn(x, par) * l);
  }
}

double CEL::loglik(const Eigen::Ref<const Eigen::ArrayXd> &wt) const
{
  if (weighted)
  {
    return -nllr - (wt * (std::log(n) - log(wt))).sum();
  }
  else
  {
    return -nllr - n * std::log(n);
  }
}


PseudoLog::PseudoLog(const Eigen::Ref<const Eigen::ArrayXd> &x,
                     const Eigen::Ref<const Eigen::ArrayXd> &w)
{
  const double n = static_cast<double>(x.size());
  const double a1 = -std::log(n) - 1.5;
  const double a2 = 2.0 * n;
  const double a3 = -0.5 * n * n;
  dplog.resize(x.size());
  sqrt_neg_d2plog.resize(x.size());

  if (w.size() == 0)
  {
    for (int i = 0; i < x.size(); ++i)
    {
      if (n * x[i] < 1.0)
      {
        dplog[i] = a2 + 2.0 * a3 * x[i];
        sqrt_neg_d2plog[i] = a2 / 2.0;
        plog_sum += a1 + a2 * x[i] + a3 * x[i] * x[i];
      }
      else
      {
        dplog[i] = 1.0 / x[i];
        sqrt_neg_d2plog[i] = 1.0 / x[i];
        plog_sum += std::log(x[i]);
      }
    }
  }
  else
  {
    for (int i = 0; i < x.size(); ++i)
    {
      if (n * x[i] < w[i])
      {
        dplog[i] = w[i] * (a2 / w[i] - n * n * x[i] / (w[i] * w[i]));
        sqrt_neg_d2plog[i] = n / sqrt(w[i]);
        plog_sum += w[i] * (log(w[i] / n) - 1.5 + a2 * x[i] / w[i] +
                            a3 * (x[i] * x[i]) / (w[i] * w[i]));
      }
      else
      {
        dplog[i] = w[i] / x[i];
        sqrt_neg_d2plog[i] = sqrt(w[i]) / x[i];
        plog_sum += w[i] * std::log(x[i]);
      }
    }
  }
}

Eigen::ArrayXd PseudoLog::plog(Eigen::VectorXd &&x)
{
  const double n = static_cast<double>(x.size());
  const double a1 = -std::log(n) - 1.5;
  const double a2 = 2.0 * n;
  const double a3 = -0.5 * n * n;
  for (int i = 0; i < x.size(); ++i)
  {
    if (n * x[i] < 1.0)
    {
      x[i] = a1 + a2 * x[i] + a3 * x[i] * x[i];
    }
    else
    {
      x[i] = std::log(x[i]);
    }
  }
  return x;
}

Eigen::ArrayXd PseudoLog::plog(Eigen::VectorXd &&x,
                               const Eigen::Ref<const Eigen::ArrayXd> &w)
{
  const double n = static_cast<double>(x.size());
  const double a2 = 2.0 * n;
  const double a3 = -0.5 * n * n;
  Eigen::ArrayXd out(x.size());
  for (int i = 0; i < x.size(); ++i)
  {
    if (n * x[i] < w[i])
    {
      out[i] = log(w[i] / n) - 1.5 + a2 * x[i] / w[i] +
               a3 * (x[i] * x[i]) / (w[i] * w[i]);
    }
    else
    {
      out[i] = log(x[i]);
    }
  }
  return out;
}

double PseudoLog::sum(const Eigen::Ref<const Eigen::VectorXd> &x,
                      const Eigen::Ref<const Eigen::ArrayXd> &w)
{
  const double n = static_cast<double>(x.size());
  const double a1 = -std::log(n) - 1.5;
  const double a2 = 2.0 * n;
  const double a3 = -0.5 * n * n;
  double out = 0;
  if (w.size() == 0)
  {
    for (int i = 0; i < x.size(); ++i)
    {
      out +=
          n * x[i] < 1.0 ? a1 + a2 * x[i] + a3 * x[i] * x[i] : std::log(x[i]);
    }
  }
  else
  {
    for (int i = 0; i < x.size(); ++i)
    {
      out +=
          n * x[i] < w[i] ? w[i] *
                                (std::log(w[i] / n) - 1.5 + a2 * x[i] / w[i] +
                                 a3 * (x[i] * x[i]) / (w[i] * w[i]))
                          : w[i] * std::log(x[i]);
    }
  }
  return out;
}
