#pragma once

#include <algorithm>
#include <cmath>
#include <kids/io/reduction.h>
#include <limits>
#include <netcdf.h>
#include <numeric>
#include <random>
#include <utility>

namespace kids::io::detail {
inline void check(int status, std::string_view context = {}) {
    if (status != NC_NOERR) {
        throw reduction::Error(reduction::ErrorCode::input,
                               std::string(context) + ": " + nc_strerror(status));
    }
}
inline double hz_factor(std::string_view unit) {
    if (unit.empty() || unit == "Hz") {
        return 1;
    }
    if (unit == "kHz") {
        return 1e3;
    }
    if (unit == "MHz") {
        return 1e6;
    }
    if (unit == "GHz") {
        return 1e9;
    }
    throw reduction::Error(reduction::ErrorCode::frequency,
                           "unsupported frequency unit: " + std::string(unit));
}
inline std::size_t elements(const std::vector<std::size_t> &shape) {
    std::size_t n = 1;
    for (auto size : shape) {
        if (size && n > static_cast<std::size_t>(std::numeric_limits<Eigen::Index>::max()) / size) {
            throw reduction::Error(reduction::ErrorCode::shape,
                                   "array size exceeds addressable range");
        }
        n *= size;
    }
    return n;
}
struct NcFile {
    int id{-1};
    NcFile() = default;
    explicit NcFile(const std::filesystem::path &p) {
        check(nc_open(p.c_str(), NC_NOWRITE, &id), p.string());
    }
    NcFile(const NcFile &) = delete;
    NcFile &operator=(const NcFile &) = delete;
    ~NcFile() {
        if (id >= 0) {
            nc_close(id);
        }
    }
    void close() {
        auto old = std::exchange(id, -1);
        if (old >= 0) {
            check(nc_close(old), "close NetCDF");
        }
    }
    std::optional<int> maybe_var(const char *name) const {
        int v;
        auto status = nc_inq_varid(id, name, &v);
        if (status == NC_ENOTVAR) {
            return std::nullopt;
        }
        check(status, name);
        return v;
    }
    int var(const char *name) const {
        int v;
        check(nc_inq_varid(id, name, &v), name);
        return v;
    }
    std::vector<std::size_t> shape(int v) const {
        int n;
        check(nc_inq_varndims(id, v, &n));
        std::vector<int> dims(n);
        check(nc_inq_vardimid(id, v, dims.data()));
        std::vector<std::size_t> result(n);
        for (int d = 0; d < n; ++d) {
            check(nc_inq_dimlen(id, dims[d], &result[d]));
        }
        elements(result);
        return result;
    }
    std::optional<double> attribute(int v, const char *name) const {
        std::size_t count;
        auto status = nc_inq_attlen(id, v, name, &count);
        if (status == NC_ENOTATT) {
            return std::nullopt;
        }
        check(status, name);
        if (count != 1) {
            throw reduction::Error(reduction::ErrorCode::input,
                                   "expected scalar attribute: " + std::string(name));
        }
        double result;
        check(nc_get_att_double(id, v, name, &result), name);
        return result;
    }
    std::optional<std::string> text_attribute(int v, const char *name) const {
        std::size_t n;
        auto status = nc_inq_attlen(id, v, name, &n);
        if (status == NC_ENOTATT) return {};
        check(status, name);
        std::string out(n, '\0');
        check(nc_get_att_text(id, v, name, out.data()), name);
        return out;
    }
    std::string units(int v) const { return text_attribute(v, "units").value_or(""); }
    void decode(int v, std::span<double> data) const {
        if (nc_inq_att(id, v, "_Unsigned", nullptr, nullptr) == NC_NOERR) {
            throw reduction::Error(reduction::ErrorCode::input,
                                   "packed unsigned reinterpretation is outside the "
                                   "supported NetCDF profile");
        }
        const double scale = attribute(v, "scale_factor").value_or(1);
        const double offset = attribute(v, "add_offset").value_or(0);
        auto fill = attribute(v, "_FillValue"), missing = attribute(v, "missing_value");
        if (!std::isfinite(scale) || !std::isfinite(offset)) {
            throw reduction::Error(reduction::ErrorCode::input,
                                   "nonfinite NetCDF packing metadata");
        }
        for (auto &x : data) {
            if ((fill && x == *fill) || (missing && x == *missing)) {
                x = std::numeric_limits<double>::quiet_NaN();
            } else {
                x = x * scale + offset;
            }
        }
    }
    void read(int v, std::span<double> data) const {
        if (data.size() != elements(shape(v))) {
            throw reduction::Error(reduction::ErrorCode::shape, "NetCDF buffer size mismatch");
        }
        if (data.empty()) {
            return;
        }
        check(nc_get_var_double(id, v, data.data()));
        decode(v, data);
    }
    double scalar(const char *name) const {
        int v = var(name);
        double x;
        read(v, {&x, 1});
        return x;
    }
    double frequency(const char *name) const { return scalar(name) * hz_factor(units(var(name))); }
    reduction::Matrix rows(int v, reduction::SampleRange range) const {
        auto s = shape(v);
        if (s.size() != 2 || range.begin < 0 || range.end < range.begin ||
            static_cast<std::size_t>(range.end) > s[0]) {
            throw reduction::Error(reduction::ErrorCode::shape, "invalid NetCDF row selection");
        }
        reduction::Matrix out(range.size(), s[1]);
        if (out.size()) {
            const std::size_t start[]{static_cast<std::size_t>(range.begin), 0},
                count[]{static_cast<std::size_t>(range.size()), s[1]};
            check(nc_get_vara_double(id, v, start, count, out.data()));
            decode(v, {out.data(), static_cast<std::size_t>(out.size())});
        }
        return out;
    }
};

struct Publication {
    std::filesystem::path destination, temporary;
    bool owns_temporary{false};
    explicit Publication(const std::filesystem::path &path) : destination(path) {
        if (std::filesystem::exists(path)) {
            throw reduction::Error(reduction::ErrorCode::input,
                                   "output already exists: " + path.string());
        }
        temporary = path;
        temporary += ".partial-" + std::to_string(std::random_device{}()) + "-" +
                     std::to_string(std::random_device{}());
    }
    ~Publication() {
        if (owns_temporary) {
            std::error_code ec;
            std::filesystem::remove(temporary, ec);
        }
    }
    void finish() {
        // A hard link in the same directory publishes atomically and fails if
        // another process has already published this destination.
        std::filesystem::create_hard_link(temporary, destination);
        std::error_code ec;
        std::filesystem::remove(temporary, ec);
    }
};
struct Product : Publication {
    NcFile file;
    explicit Product(const std::filesystem::path &path) : Publication(path) {
        check(nc_create(temporary.c_str(), NC_NETCDF4 | NC_NOCLOBBER, &file.id),
              temporary.string());
        owns_temporary = true;
    }
    void finish() {
        file.close();
        Publication::finish();
    }
    int dim(const char *name, std::size_t n) {
        int d;
        check(nc_def_dim(file.id, name, n, &d), name);
        return d;
    }
    int var(const char *name, nc_type type, std::initializer_list<int> dims) {
        int v;
        check(nc_def_var(file.id, name, type, dims.size(), dims.begin(), &v), name);
        return v;
    }
    void text(const char *name, std::string_view value, int v = NC_GLOBAL) {
        check(nc_put_att_text(file.id, v, name, value.size(), value.data()), name);
    }
    void number(const char *name, double value) {
        check(nc_put_att_double(file.id, NC_GLOBAL, name, NC_DOUBLE, 1, &value), name);
    }
    void common(const AcquisitionInfo &input, const char *kind) {
        text("contract", reduction::contract_version);
        text("kind", kind);
        text("source", input.source);
        text("channel_identity", "original TolTEC tone column, zero based");
        for (const auto &[key, value] : input.metadata) {
            number(key.c_str(), value);
        }
    }
    void put(int v, reduction::Samples data) {
        if (data.size()) {
            check(nc_put_var_double(file.id, v, data.data()));
        }
    }
    void put_ints(int v, const auto &values) {
        std::vector<long long> copy(values.begin(), values.end());
        if (!copy.empty()) {
            check(nc_put_var_longlong(file.id, v, copy.data()));
        }
    }
};
} // namespace kids::io::detail
