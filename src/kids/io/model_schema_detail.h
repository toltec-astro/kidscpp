#pragma once
#include <kids/reduction/model_schema.h>
#include <kids/reduction/types.h>
#include <yaml-cpp/yaml.h>

namespace kids::io::detail {
inline YAML::Node model_schema_node(const reduction::ModelSchema &schema) {
    reduction::validate_model_schema(schema);
    YAML::Node node;
    node["name"] = schema.name;
    node["version"] = schema.version;
    for (const auto &p : schema.parameters) {
        YAML::Node parameter;
        parameter["name"] = p.name;
        parameter["unit"] = p.unit;
        node["parameters"].push_back(parameter);
    }
    return node;
}
inline reduction::ModelSchema read_model_schema(const YAML::Node &node) {
    if (!node.IsMap() || !node["parameters"].IsSequence())
        throw reduction::Error(reduction::ErrorCode::calibration, "invalid model_schema metadata");
    reduction::ModelSchema schema{
        node["name"].as<std::string>(), node["version"].as<std::uint32_t>(), {}};
    for (const auto &p : node["parameters"])
        schema.parameters.push_back({p["name"].as<std::string>(), p["unit"].as<std::string>()});
    reduction::validate_model_schema(schema);
    return schema;
}
inline YAML::Node ecsv_metadata(const YAML::Node &source) {
    YAML::Node result(YAML::NodeType::Map);
    auto add = [&](const YAML::Node &map) {
        if (!map.IsMap())
            throw reduction::Error(reduction::ErrorCode::input, "invalid ECSV metadata map");
        for (const auto &entry : map) {
            auto key = entry.first.as<std::string>();
            if (result[key])
                throw reduction::Error(reduction::ErrorCode::input,
                                       "duplicate ECSV metadata: " + key);
            result[key] = entry.second;
        }
    };
    if (source.IsMap())
        add(source);
    else if (source.IsSequence())
        for (const auto &map : source)
            add(map);
    else if (!source.IsNull())
        throw reduction::Error(reduction::ErrorCode::input, "invalid ECSV metadata");
    return result;
}
} // namespace kids::io::detail
