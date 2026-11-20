#include "joint_writer_cxx.h"
#include "joint_writer_detail.h"

namespace kids::io {
namespace {
// The C++ library can embed its own static NetCDF runtime. Keep each handle
// with the API that opened it; both adapters use the same output definition.
struct CxxWriter {
  netCDF::NcFile &file;
  std::vector<netCDF::NcDim> dims;
  std::vector<netCDF::NcVar> vars;
  bool has_variable(const char *name) { return !file.getVar(name).isNull(); }
  void begin() {}
  void end() {}
  int dimension(const char *name, reduce::Index size) {
    auto dim = file.getDim(name);
    if (dim.isNull())
      dim = file.addDim(name, size);
    else if (dim.getSize() != static_cast<std::size_t>(size))
      throw reduce::Error(reduce::ErrorCode::shape,
                          "joint output axes changed");
    dims.push_back(dim);
    return dims.size() - 1;
  }
  int variable(const char *name, nc_type type,
               std::initializer_list<int> dimensions) {
    auto var = file.getVar(name);
    if (var.isNull()) {
      std::vector<netCDF::NcDim> shape;
      for (auto d : dimensions)
        shape.push_back(dims[d]);
      const netCDF::NcType &t =
          type == NC_BYTE ? static_cast<const netCDF::NcType &>(netCDF::ncByte)
          : type == NC_INT
              ? static_cast<const netCDF::NcType &>(netCDF::ncInt)
              : static_cast<const netCDF::NcType &>(netCDF::ncDouble);
      var = file.addVar(name, t, shape);
    }
    vars.push_back(var);
    return vars.size() - 1;
  }
  std::optional<std::string> attribute(const char *name) {
    auto attrs = file.getAtts();
    auto found = attrs.find(name);
    if (found == attrs.end())
      return std::nullopt;
    std::string value;
    found->second.getValues(value);
    return value;
  }
  void text(int var, const char *name, const std::string &value) {
    if (var == NC_GLOBAL)
      file.putAtt(name, value);
    else
      vars[var].putAtt(name, value);
  }
  void numbers(int var, const char *name, const std::vector<double> &value) {
    vars[var].putAtt(name, netCDF::ncDouble, value.size(), value.data());
  }
  void put(int var, const std::vector<std::size_t> &offset,
           const std::vector<std::size_t> &count, const double *values) {
    vars[var].putVar(offset, count, values);
  }
};
} // namespace
void append_joint_timestream(
    netCDF::NcFile &file, const netCDF::NcDim &samples, reduce::Index start,
    std::span<const reduce::JointTimeStreamResult> groups) {
  CxxWriter writer{file, {samples}, {}};
  detail::append_joint(writer, 0, start, groups);
}
} // namespace kids::io
