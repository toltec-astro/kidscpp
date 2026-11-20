#pragma once

#include <Eigen/Cholesky>
#include <Eigen/SVD>
#include <complex>
#include <kids/reduce/timestream.h>
#include <limits>
#include <numeric>
#include <vector>
#include <kids/model/nonlinear.h>

namespace kids::reduce {
/// Simultaneous physical response. Rows are channels, columns are resonators.
/// IQ covariance order is all I then all Q, in calibrated signal units.
struct JointSolveResult {
  Matrix fr, r; // sample,resonator; x at a probe is probe/fr - 1.
  Eigen::VectorXd residual_norm, condition;
  Eigen::VectorXi rank;
  Eigen::Array<std::uint16_t, Eigen::Dynamic, 1> flags;
};

/// Joint physical solving near the sweep reference, with fixed gain/coupling.
/// No channel is assigned a primary resonator. No neighbour is held constant.
class JointTimeStreamSolver {
public:
  explicit JointTimeStreamSolver(
      JointModel model, double rank_rtol = 1e-8,
      double condition_max = std::numeric_limits<double>::infinity())
      : model_(std::move(model)), rank_rtol_(rank_rtol),
        condition_max_(condition_max) {
    const auto m = model_.probes.size(), n = model_.fr.size();
    if (!model_.b.size()) model_.b = Eigen::VectorXd::Zero(n);
    if (model_.b.size() != n || !model_.b.allFinite() || (model_.b.array() < 0).any() ||
        (model_.nonlinear_branch != "unique" && model_.nonlinear_branch != "increasing" &&
         model_.nonlinear_branch != "decreasing"))
      throw Error(ErrorCode::model_params, "invalid nonlinear drive or branch");
    if (!m || !n || model_.r.size() != n || model_.gain.size() != m ||
        model_.coupling.rows() != m || model_.coupling.cols() != n ||
        model_.iq_covariance.rows() != 2 * m ||
        model_.iq_covariance.cols() != 2 * m || !model_.probes.allFinite() ||
        !model_.fr.allFinite() || !model_.r.allFinite() ||
        !model_.gain.allFinite() || !model_.coupling.allFinite() ||
        !model_.iq_covariance.allFinite() ||
        (model_.probes.array() <= 0).any() || (model_.fr.array() <= 0).any() ||
        (model_.r.array() <= 0).any() || !std::isfinite(rank_rtol_) ||
        rank_rtol_ <= 0 || rank_rtol_ >= 1 || std::isnan(condition_max_) ||
        condition_max_ <= 1)
      throw Error(ErrorCode::model_params,
                  "invalid joint physical calibration");
    if (model_.nonlinear_branch == "unique" &&
        (model_.b.array() / (2 * model_.r.array().cube()) > .75).any())
      throw Error(ErrorCode::model_params, "nonunique reference response");
    if (!model_.iq_covariance.isApprox(model_.iq_covariance.transpose()))
      throw Error(ErrorCode::model_params,
                  "joint IQ covariance must be symmetric");
    Eigen::LLT<Matrix> factor(model_.iq_covariance);
    if (factor.info() != Eigen::Success)
      throw Error(ErrorCode::model_params,
                  "joint IQ covariance must be positive definite");
    whitening_ = factor.matrixL().solve(Matrix::Identity(2 * m, 2 * m));
    Eigen::VectorXd predicted;
    Matrix jac;
    response(Eigen::VectorXd::Zero(2 * n), predicted, jac);
    if (!predicted.allFinite() || !jac.allFinite())
      throw Error(ErrorCode::model_params, "nonfinite joint response");
    Eigen::JacobiSVD<Matrix> svd(whitening_ * jac,
                                 Eigen::ComputeThinU | Eigen::ComputeThinV);
    singular_values_ = svd.singularValues();
    rank_ =
        (singular_values_.array() > rank_rtol_ * singular_values_(0)).count();
    condition_ = rank_ == 2 * n
                     ? singular_values_(0) / singular_values_(2 * n - 1)
                     : std::numeric_limits<double>::infinity();
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    covariance_ = Matrix::Constant(2 * n, 2 * n, nan);
    noise_amplification_ = Eigen::VectorXd::Constant(2 * n, nan);
    if (rank_ != 2 * n) {
      flags_ = singular_response;
    } else {
      Matrix inverse =
          svd.matrixV() * singular_values_.cwiseInverse().asDiagonal();
      covariance_ = inverse * inverse.transpose();
      Matrix whitened = whitening_ * jac;
      for (Eigen::Index j = 0; j < n; ++j) {
        Eigen::JacobiSVD<Matrix> local(whitened.middleCols(2 * j, 2),
                                       Eigen::ComputeThinV);
        Matrix li = local.matrixV() *
                    local.singularValues().cwiseInverse().asDiagonal();
        Matrix known = li * li.transpose();
        for (Eigen::Index a = 0; a < 2; ++a)
          noise_amplification_(2 * j + a) =
              std::sqrt(covariance_(2 * j + a, 2 * j + a) / known(a, a));
      }
      if (condition_ > condition_max_)
        flags_ = condition_high;
    }
  }
  /// Reference-state SampleFlag bits; no shared calibration uncertainty
  /// included.
  auto flags() const { return flags_; }
  /// State covariance in the documented scaled coordinates; NaN if unresolved.
  const auto &covariance() const { return covariance_; }
  /// Noise standard deviation relative to all other detector states known.
  const auto &noise_amplification() const { return noise_amplification_; }
  auto rank() const { return rank_; }
  double condition() const { return condition_; }
  const auto &singular_values() const { return singular_values_; }
  /// Jacobian columns: dr/r_ref, dfr/(2*r_ref*fr_ref), alternating by
  /// resonator.
  Matrix response_jacobian() const {
    Eigen::VectorXd prediction;
    Matrix jac;
    response(Eigen::VectorXd::Zero(2 * model_.fr.size()), prediction, jac);
    return jac;
  }
  JointSolveResult solve(Samples i, Samples q, double normalization=1.) const {
    const auto n=model_.fr.size();
    const Eigen::VectorXd zero=Eigen::VectorXd::Zero(2*n);
    std::vector<Eigen::VectorXd> starts{zero};
    for (double scale:{.5,2.}) {
      Eigen::VectorXd state=zero;
      for (Index j=0;j<n;++j) state(2*j)=scale-1;
      starts.push_back(state);
    }
    for (double shift:{-1.,1.}) {
      Eigen::VectorXd state=zero;
      for (Index j=0;j<n;++j) state(2*j+1)=shift;
      starts.push_back(state);
    }
    std::vector<Index> order(n); std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](Index a,Index b){return model_.fr(a)<model_.fr(b);});
    for (Index j=1;j<n;++j) {
      Eigen::VectorXd state=zero;
      const auto a=order[j-1],b=order[j];
      state(2*a+1)=(model_.fr(b)/model_.fr(a)-1)/(2*model_.r(a));
      state(2*b+1)=(model_.fr(a)/model_.fr(b)-1)/(2*model_.r(b));
      starts.push_back(state);
    }
    std::vector<JointSolveResult> candidates;
    for (const auto &start:starts) candidates.push_back(solve_local(i,q,normalization,start));
    auto out=candidates.front();
    constexpr auto failure_mask=std::uint16_t(~std::uint16_t(condition_high));
    auto state_of=[&](const JointSolveResult &c,Index sample) {
      Eigen::VectorXd state(2*n);
      for (Index j=0;j<n;++j) {
        state(2*j)=c.r(sample,j)/model_.r(j)-1;
        state(2*j+1)=(c.fr(sample,j)/model_.fr(j)-1)/(2*model_.r(j));
      }
      return state;
    };
    for (Index sample=0;sample<i.rows();++sample) {
      std::size_t chosen=0;
      double best=std::numeric_limits<double>::infinity();
      for (std::size_t k=0;k<candidates.size();++k) {
        const auto &c=candidates[k]; const double score=std::pow(c.residual_norm(sample),2);
        if (!(c.flags(sample)&failure_mask) && score<best-1e-6) {chosen=k;best=score;}
      }
      if (!std::isfinite(best)) continue;
      const auto &accepted=candidates[chosen];
      out.r.row(sample)=accepted.r.row(sample); out.fr.row(sample)=accepted.fr.row(sample);
      out.flags(sample)=accepted.flags(sample); out.residual_norm(sample)=accepted.residual_norm(sample);
      out.rank(sample)=accepted.rank(sample); out.condition(sample)=accepted.condition(sample);
      const auto state=state_of(accepted,sample);
      Eigen::VectorXd predicted; Matrix jac; response(state,predicted,jac);
      for (const auto &c:candidates) {
        if (c.flags(sample)&failure_mask || std::abs(std::pow(c.residual_norm(sample),2)-best)>9.) continue;
        if ((whitening_*jac*(state_of(c,sample)-state)).norm()>5.) {
          out.flags(sample)|=ambiguous_solution;
          out.r.row(sample).setConstant(std::numeric_limits<double>::quiet_NaN());
          out.fr.row(sample).setConstant(std::numeric_limits<double>::quiet_NaN());
          break;
        }
      }
    }
    return out;
  }

private:
  JointSolveResult solve_local(Samples i, Samples q, double normalization,
                              const Eigen::VectorXd &initial) const {
    const auto m = model_.probes.size(), n = model_.fr.size(), nt = i.rows();
    if (i.cols() != m || q.rows() != nt || q.cols() != m ||
        !std::isfinite(normalization) || normalization <= 0)
      throw Error(ErrorCode::shape, "joint IQ axes or normalization disagree");
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    JointSolveResult out{
        Matrix::Constant(nt, n, nan), Matrix::Constant(nt, n, nan),
        Eigen::VectorXd::Constant(nt, nan),
        Eigen::VectorXd::Constant(nt, condition_),
        Eigen::VectorXi::Constant(nt, static_cast<int>(rank_)),
        Eigen::Array<std::uint16_t, Eigen::Dynamic, 1>::Zero(nt)};
    for (Eigen::Index s = 0; s < nt; ++s) {
      out.flags(s) = flags_;
      if (rank_ != 2 * n) {
        out.flags(s) = singular_response;
        continue;
      }
      Eigen::VectorXd observed(2 * m);
      observed << i.row(s).transpose(), q.row(s).transpose();
      observed /= normalization;
      if (!observed.allFinite()) {
        out.flags(s) |= nonfinite_input;
        continue;
      }
      Eigen::VectorXd state = initial, predicted;
      Matrix jac;
      bool converged = false;
      int iteration = 0;
      for (; iteration < 30; ++iteration) {
        response(state, predicted, jac);
        if (!predicted.allFinite() || !jac.allFinite()) {
          out.flags(s) |= nonfinite_output;
          break;
        }
        Eigen::VectorXd residual = whitening_ * (observed - predicted);
        Eigen::JacobiSVD<Matrix> svd(whitening_ * jac,
                                     Eigen::ComputeThinU | Eigen::ComputeThinV);
        svd.setThreshold(rank_rtol_);
        out.rank(s) = static_cast<int>(svd.rank());
        out.condition(s) = svd.rank() == 2 * n
            ? svd.singularValues()(0) / svd.singularValues()(2 * n - 1)
            : std::numeric_limits<double>::infinity();
        if (svd.rank() != 2 * n) {
          out.flags(s) |= singular_response;
          break;
        }
        const auto values = svd.singularValues();
        if (values(0) / values(2 * n - 1) > condition_max_)
          out.flags(s) |= condition_high;
        Eigen::VectorXd step = svd.solve(residual);
        if (step.cwiseAbs().maxCoeff() < 1e-9) {
          converged = true;
          break;
        }
        bool accepted = false;
        for (double scale = 1.; scale >= 1. / 1024; scale *= .5) {
          Eigen::VectorXd candidate = state + scale * step;
          bool physical = true;
          for (Eigen::Index j = 0; j < n; ++j)
            physical &= candidate(2 * j) > -1 &&
                        1 + 2 * model_.r(j) * candidate(2 * j + 1) > 0;
          if (!physical)
            continue;
          Eigen::VectorXd test;
          Matrix unused;
          response(candidate, test, unused);
          if ((whitening_ * (observed - test)).squaredNorm() <
              residual.squaredNorm()) {
            state = candidate;
            accepted = true;
            break;
          }
        }
        if (!accepted) {
          converged = step.cwiseAbs().maxCoeff() < 1e-7;
          if (!converged) out.flags(s) |= stalled;
          break;
        }
      }
      if (!converged) {
        if (!(out.flags(s) & (singular_response | nonfinite_output)))
          out.flags(s) |= recovery_failed;
        if (iteration == 30) out.flags(s) |= iteration_limit;
        continue;
      }
      response(state, predicted, jac);
      out.residual_norm(s) = (whitening_ * (observed - predicted)).norm();
      for (Eigen::Index j = 0; j < n; ++j) {
        out.r(s, j) = model_.r(j) * (1 + state(2 * j));
        out.fr(s, j) = model_.fr(j) * (1 + 2 * model_.r(j) * state(2 * j + 1));
      }
    }
    return out;
  }

public:
  /// Evaluate fixed-drive response and Jacobian in scaled detector coordinates.
  void response(const Eigen::VectorXd &state, Eigen::VectorXd &prediction,
                Matrix &jac) const {
    const auto m = model_.probes.size(), n = model_.fr.size();
    prediction.resize(2 * m);
    jac.resize(2 * m, 2 * n);
    const std::complex<double> imaginary(0, 1);
    for (Eigen::Index k = 0; k < m; ++k) {
      std::complex<double> z = 1.;
      for (Eigen::Index j = 0; j < n; ++j) {
        const auto fr = model_.fr(j) * (1 + 2 * model_.r(j) * state(2 * j + 1));
        const double loss = model_.r(j) * (1 + state(2 * j));
        const double a = model_.b(j) / (2 * loss * loss * loss);
        const auto [y, slope] = stationary_detuning(
            (model_.probes(k) / fr - 1) / (2 * loss), a, model_.nonlinear_branch);
        const std::complex<double> w(loss, 2 * loss * y);
        z -= model_.coupling(k, j) / w;
        const auto d = model_.gain(k) * model_.coupling(k, j) / (w * w);
        const double dx_dr = -2 * model_.b(j) * loss / (std::norm(w)*std::norm(w)*slope);
        const auto dr = d * (1. + imaginary*dx_dr) * model_.r(j);
        const auto df = -imaginary * d * model_.probes(k) / (fr * fr) *
                        (2 * model_.r(j) * model_.fr(j)) / slope;
        jac(k, 2 * j) = dr.real();
        jac(k + m, 2 * j) = dr.imag();
        jac(k, 2 * j + 1) = df.real();
        jac(k + m, 2 * j + 1) = df.imag();
      }
      z *= model_.gain(k);
      prediction(k) = z.real();
      prediction(k + m) = z.imag();
    }
  }
private:
  JointModel model_;
  double rank_rtol_, condition_, condition_max_;
  std::uint8_t flags_{valid};
  Matrix covariance_;
  Eigen::VectorXd noise_amplification_;
  Eigen::Index rank_;
  Matrix whitening_;
  Eigen::VectorXd singular_values_;
};
} // namespace kids::reduce
