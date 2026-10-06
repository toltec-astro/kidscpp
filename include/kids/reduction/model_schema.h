#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace kids::reduction {
struct ParameterColumn {
    std::string name;
    std::string unit; // empty: native instrument units
    bool operator==(const ParameterColumn &) const = default;
};
// The stored model is data, independent of the set of available evaluators.
struct ModelSchema {
    std::string name;
    std::uint32_t version{1};
    std::vector<ParameterColumn> parameters; // matrix column order
    bool operator==(const ModelSchema &) const = default;
};
void validate_model_schema(const ModelSchema &schema);
} // namespace kids::reduction
