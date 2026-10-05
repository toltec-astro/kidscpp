#pragma once

#include <Eigen/Core>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace kids::reduction {

inline constexpr std::string_view contract_version = "kids.reduction/1";
using Eigen::Index;
using Matrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
using Counts = Eigen::Matrix<Index, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
using Mask = Eigen::Matrix<std::uint8_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
using Samples = Eigen::Ref<const Matrix>;
using Output = Eigen::Ref<Matrix>;

enum class ErrorCode { shape, selection, frequency, calibration, normalization, input };

class Error : public std::invalid_argument {
  public:
    Error(ErrorCode code, const std::string &message)
        : std::invalid_argument(message), code_(code) {}
    [[nodiscard]] ErrorCode code() const noexcept { return code_; }

  private:
    ErrorCode code_;
};

struct SampleRange {
    Index begin{};
    Index end{}; // exclusive, in the original acquisition's coordinates
    [[nodiscard]] Index size() const noexcept { return end - begin; }
    bool operator==(const SampleRange &) const = default;
};

// Returns input column indices in requested identity order. Empty selection
// means all channels. IDs must be unique and nonnegative, including the
// request.
[[nodiscard]] std::vector<Eigen::Index> select_channels(std::span<const Index> available,
                                                        std::span<const Index> selected = {});

} // namespace kids::reduction
