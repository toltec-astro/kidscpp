#pragma once
#include <kids/data/types.h>
#include <kids/model/schema.h>
#include <optional>

namespace kids::reduce {
struct ModelParamsTable {
  std::vector<Index> channels;
  Eigen::VectorXd f_in_hz;
  ModelSchema model;
  Matrix parameters; // (channel, parameter), ordered by model.parameters
  std::optional<double> accumlen;
  std::string source;
  Eigen::VectorXd
      f_out_hz; // optional recorded fit output; not this reduction's result
  std::vector<std::uint32_t>
      fit_flags; // optional opaque source flags, in channel order
};

} // namespace kids::reduce
