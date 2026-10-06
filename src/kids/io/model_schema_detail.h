#pragma once
#include <kids/model/schema.h>
#include <kids/data/types.h>
#include <yaml-cpp/yaml.h>

namespace kids::io::detail {
inline YAML::Node model_schema_node(const reduce::ModelSchema &schema) {
    reduce::validate_model_schema(schema);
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
inline reduce::ModelSchema read_model_schema(const YAML::Node &node) {
    if (!node.IsMap() || !node["parameters"].IsSequence())
        throw reduce::Error(reduce::ErrorCode::model_params, "invalid model_schema metadata");
    reduce::ModelSchema schema{
        node["name"].as<std::string>(), node["version"].as<std::uint32_t>(), {}};
    for (const auto &p : node["parameters"])
        schema.parameters.push_back({p["name"].as<std::string>(), p["unit"].as<std::string>()});
    reduce::validate_model_schema(schema);
    return schema;
}
inline YAML::Node ecsv_metadata(const YAML::Node &source) {
    YAML::Node result(YAML::NodeType::Map);
    auto add = [&](const YAML::Node &map) {
        if (!map.IsMap())
            throw reduce::Error(reduce::ErrorCode::input, "invalid ECSV metadata map");
        for (const auto &entry : map) {
            auto key = entry.first.as<std::string>();
            if (result[key])
                throw reduce::Error(reduce::ErrorCode::input,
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
        throw reduce::Error(reduce::ErrorCode::input, "invalid ECSV metadata");
    return result;
}
} // namespace kids::io::detail
