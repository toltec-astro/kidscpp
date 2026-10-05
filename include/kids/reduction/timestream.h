#pragma once

#include "types.h"
#include <array>
#include <optional>
#include <string>

namespace kids::reduction {

// The scientific model schema is independent of I/O and execution policy.
struct S21WithGainLinTrend {
    static constexpr std::array<std::string_view, 11> parameter_names{
        "fp",    "Qr",     "Qc",     "fr",         "A",         "normI",
        "normQ", "slopeI", "slopeQ", "interceptI", "interceptQ"};
};

struct Calibration {
    std::vector<Index> channels;
    Eigen::VectorXd f_in_hz;
    Matrix parameters; // (channel, parameter), ordered by parameter_names
    std::optional<double> accumlen;
    std::string source;
    Eigen::VectorXd f_out_hz; // optional recorded fit output; not this reduction's result
    std::vector<std::uint32_t> fit_flags; // optional opaque source flags, in channel order
};

enum CalibrationFlag : std::uint8_t {
    calibration_good = 0,
    nonphysical_model = 1,
    unusable_model = 2
};

class PreparedCalibration {
  public:
    [[nodiscard]] const Calibration &calibration() const noexcept { return calibration_; }
    [[nodiscard]] const Matrix &coefficients() const noexcept { return coefficients_; }
    [[nodiscard]] const auto &flags() const noexcept { return flags_; }
    [[nodiscard]] Eigen::Index channels() const noexcept { return coefficients_.cols(); }

  private:
    Calibration calibration_;
    Matrix coefficients_; // mi, mq, gainI, gainQ, norm2, Qc, A by channel
    Eigen::Array<std::uint8_t, Eigen::Dynamic, 1> flags_;
    friend PreparedCalibration prepare_calibration(const Calibration &, std::span<const Index>);
};

// Align by identity, never by coincidental row count. Every requested channel
// must have exactly one model row. Bad model rows are retained and flagged;
// identity/schema errors remain fatal. Extra unselected rows are allowed.
[[nodiscard]] PreparedCalibration prepare_calibration(const Calibration &calibration,
                                                      std::span<const Index> channels);

[[nodiscard]] double iq_normalization(double data_accumlen, double calibration_accumlen);

enum SampleFlag : std::uint8_t {
    valid = 0,
    nonfinite_input = 1,
    singular_response = 2,
    nonfinite_output = 4,
    invalid_calibration = 8
};

struct SolveWorkspace {
    Matrix di, dq, u, v, denominator;
    void resize(Eigen::Index samples, Eigen::Index channels);
};
struct SolvedTimeStream {
    Matrix x, r;
    Mask flags;
};

// Inputs are in prepared channel order. Output and workspace must not alias
// inputs or one another. Shape is checked at entry; workspace can be reused.
// Invalid responses produce NaN in both outputs and explicit flag bits.
void solve_into(Samples i, Samples q, const PreparedCalibration &calibration, double normalization,
                Output x, Output r, Eigen::Ref<Mask> flags, SolveWorkspace &workspace);
[[nodiscard]] SolvedTimeStream solve_timestream(Samples i, Samples q,
                                                const PreparedCalibration &calibration,
                                                double normalization = 1.0);

} // namespace kids::reduction
