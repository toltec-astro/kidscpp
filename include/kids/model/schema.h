#pragma once

/** @file
 * @brief Data-driven model names, versions and parameter columns.
 * @ingroup kids_model
 */
/** @addtogroup kids_model
 * @{
 */
#include <cstdint>
#include <string>
#include <vector>

namespace kids::reduce {
/// One named parameter column with its scientific unit.
struct ParameterColumn {
  std::string name; ///< Unique non-reserved identifier.
  std::string unit; ///< Empty means native instrument units.
  bool operator==(const ParameterColumn &) const = default;
};
/// The stored model is data, independent of the set of available evaluators.
struct ModelSchema {
  std::string name; ///< Evaluator/model family name.
  std::uint32_t version{1}; ///< Positive schema version.
  std::vector<ParameterColumn> parameters; ///< Parameter-matrix column order.
  bool operator==(const ModelSchema &) const = default;
};
/// Require a nonempty name, positive version and valid unique parameter names.
/// This validates storage syntax, not whether a numerical evaluator is supported.
void validate_model_schema(const ModelSchema &schema);
} // namespace kids::reduce

/** @} */
