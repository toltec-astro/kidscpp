#pragma once

#include <array>
#include <kids/data/model_params.h>
#include <kids/data/types.h>
#include <kids/data/views.h>
#include <kids/model/schema.h>
#include <optional>
#include <string>

namespace kids::reduce {

enum ModelFlag : std::uint8_t {
  model_good = 0,
  nonphysical_model = 1,
  unusable_model = 2
};

struct TimeStreamSolverResult;
struct SolveWorkspace;

// Align by identity, never by coincidental row count. Every requested channel
// must have exactly one model row. Bad model rows are retained and flagged;
// identity/schema errors remain fatal. Extra unselected rows are allowed.
class TimeStreamSolver {
public:
  // Align once by channel identity and compile model coefficients for reuse.
  explicit TimeStreamSolver(const ModelParamsTable &,
                            std::span<const Index> channels);
  [[nodiscard]] TimeStreamSolverResult
  operator()(TimestreamView input, double normalization = 1.) const;
  [[nodiscard]] const ModelParamsTable &model_params() const noexcept {
    return model_params_;
  }
  [[nodiscard]] const Matrix &coefficients() const noexcept {
    return coefficients_;
  }
  [[nodiscard]] const auto &flags() const noexcept { return flags_; }
  [[nodiscard]] Eigen::Index channels() const noexcept {
    return coefficients_.cols();
  }

private:
  ModelParamsTable model_params_;
  Matrix coefficients_; // mi, mq, gainI, gainQ, norm2, Qc, A by channel
  Eigen::Array<std::uint8_t, Eigen::Dynamic, 1> flags_;
};

[[nodiscard]] double iq_normalization(double data_accumlen,
                                      double model_params_accumlen);

enum SampleFlag : std::uint8_t {
  valid = 0,
  nonfinite_input = 1,
  singular_response = 2,
  nonfinite_output = 4,
  invalid_model = 8
};

struct SolveWorkspace {
  Matrix di, dq, u, v, denominator;
  void resize(Eigen::Index samples, Eigen::Index channels);
};
struct TimeStreamSolverResult {
  Matrix x, r;
  Mask flags;
};

// Inputs are in prepared channel order. Output and workspace must not alias
// inputs or one another. Shape is checked at entry; workspace can be reused.
// Invalid responses produce NaN in both outputs and explicit flag bits.
void solve_into(Samples i, Samples q, const TimeStreamSolver &model_params,
                double normalization, Output x, Output r,
                Eigen::Ref<Mask> flags, SolveWorkspace &workspace);
[[nodiscard]] TimeStreamSolverResult
solve_timestream(Samples i, Samples q, const TimeStreamSolver &model_params,
                 double normalization = 1.0);

} // namespace kids::reduce
