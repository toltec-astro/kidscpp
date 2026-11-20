#pragma once

#include <Eigen/Cholesky>
#include <Eigen/SVD>
#include <complex>
#include <kids/reduce/timestream.h>
#include <limits>

namespace kids::reduce {
/// Simultaneous physical response. Rows are channels, columns are resonators.
/// IQ covariance order is all I then all Q, in calibrated signal units.
struct JointSolveResult {
  Matrix fr, r; // sample,resonator; x at a probe is probe/fr - 1.
  Eigen::VectorXd residual_norm, condition;
  Eigen::VectorXi rank;
  Eigen::Array<std::uint8_t, Eigen::Dynamic, 1> flags;
};

/// Joint physical inversion near the sweep reference, with fixed gain/coupling.
/// No channel is assigned a primary resonator. No neighbour is held constant.
class JointTimeStreamSolver {
public:
  explicit JointTimeStreamSolver(
      JointModel model, double rank_rtol = 1e-8,
      double condition_max = std::numeric_limits<double>::infinity())
      : model_(std::move(model)), rank_rtol_(rank_rtol),
        condition_max_(condition_max) {
    const auto m = model_.probes.size(), n = model_.fr.size();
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
  JointSolveResult solve(Samples i, Samples q,
                         double normalization = 1.) const {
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
        Eigen::Array<std::uint8_t, Eigen::Dynamic, 1>::Zero(nt)};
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
      Eigen::VectorXd state = Eigen::VectorXd::Zero(2 * n), predicted;
      Matrix jac;
      bool converged = false;
      for (int iteration = 0; iteration < 30; ++iteration) {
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
          break;
        }
      }
      if (!converged) {
        if (!(out.flags(s) & (singular_response | nonfinite_output)))
          out.flags(s) |= recovery_failed;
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

private:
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
        const std::complex<double> w(model_.r(j) * (1 + state(2 * j)),
                                     model_.probes(k) / fr - 1);
        z -= model_.coupling(k, j) / w;
        const auto d = model_.gain(k) * model_.coupling(k, j) / (w * w);
        const auto dr = d * model_.r(j);
        const auto df = -imaginary * d * model_.probes(k) / (fr * fr) *
                        (2 * model_.r(j) * model_.fr(j));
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
