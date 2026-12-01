#pragma once

/** @file
 * @brief Model parameter rows and their explicit input-block association.
 * @ingroup kids_model
 */
/** @addtogroup kids_model
 * @{
 */
#include <kids/data/types.h>
#include <kids/model/schema.h>
#include <optional>
#include <limits>

namespace kids::reduce {
struct BlockIndex;
/// Physical response at fixed probes; IQ covariance orders all I then all Q.
struct JointModel {
  Eigen::VectorXd probes, fr, r, b;
  std::string nonlinear_branch{"unique"};
  Eigen::VectorXcd gain;
  Eigen::MatrixXcd coupling;
  Matrix iq_covariance;
};
/// One complete calibration-scoped group; no primary-resonator assignment.
struct JointCalibration {
  std::string group_id, gain_family, noise_source;
  std::string report_model; ///< Complete group from the ECSV report metadata.
  std::vector<Index> channels;
  std::vector<std::string> resonator_ids;
  JointModel model;
  std::uint32_t fit_flag{};
  double rank_rtol{1e-8};
  double condition_max{std::numeric_limits<double>::infinity()};
};
/// Channel-identified model rows with a data-driven parameter schema.
/// Source fit flags and optional output frequencies are retained independently
/// of inverse-solver validity flags. Unbound tables are valid for array-level use.
struct ModelParamsTable {
  std::vector<Index> channels; ///< Original channel IDs, one per parameter row.
  Eigen::VectorXd f_in_hz; ///< Applied input tone frequency per row, Hz.
  ModelSchema model; ///< Model identity and ordered parameter columns.
  std::vector<JointCalibration> joint_models; ///< Complete selected physical groups.
  Matrix parameters; ///< (channel, parameter), ordered by model.parameters.
  std::optional<double> accumlen; ///< Model's accumulation length when known.
  std::string source; ///< Provenance of the header, ECSV or fitted data.
  Eigen::VectorXd
      f_out_hz; ///< Optional recorded fit output; not this reduction's result.
  std::vector<std::uint32_t>
      fit_flags; ///< Optional opaque source flags, in channel order.
  /// Input block to which this table applies, distinct from its source sweep.
  /// Unbound tables remain valid for array-level math and model-file inspection.
  std::optional<Index> block;
  std::uint64_t source_token{}; ///< Binding acquisition generation, not serialized.
};

/// Associate header/ECSV/resident model data with an identified input block.
/// Rebinding is explicit; the original source provenance is retained.
/// Checks channel membership in that block; TimeStreamSolver validates the schema
/// and parameter arrays when preparing numerical coefficients.
[[nodiscard]] ModelParamsTable bind_model_params(ModelParamsTable table,
                                                 const BlockIndex &index,
                                                 Index block);

} // namespace kids::reduce

/** @} */
