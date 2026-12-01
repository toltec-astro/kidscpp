#include "joint_writer_detail.h"
#include "netcdf_detail.h"
#include <kids/model/flags.h>
#include <yaml-cpp/yaml.h>

namespace kids::io {
using namespace reduce;
using detail::check;
namespace detail {
YAML::Node vector_node(const Eigen::VectorXd &v) {
  YAML::Node node(YAML::NodeType::Sequence);
  for (Index i = 0; i < v.size(); ++i)
    node.push_back(v(i));
  return node;
}
YAML::Node matrix_node(const Matrix &v) {
  YAML::Node node(YAML::NodeType::Sequence);
  for (Index i = 0; i < v.rows(); ++i)
    node.push_back(vector_node(v.row(i).transpose()));
  return node;
}
std::string
joint_group_metadata(std::span<const JointTimeStreamResult> groups) {
  YAML::Node result(YAML::NodeType::Sequence);
  Index resonator = 0, association = 0;
  for (const auto &g : groups) {
    const auto &c = g.calibration;
    YAML::Node row;
    row["group_id"] = c.group_id;
    if (!c.report_model.empty()) row["model_report"] = YAML::Load(c.report_model);
    row["drive_b"] = vector_node(c.model.b);
    row["nonlinear_branch"] = c.model.nonlinear_branch;
    row["gain_family"] = c.gain_family;
    row["channels"] = c.channels;
    row["resonator_ids"] = c.resonator_ids;
    row["resonator_start"] = resonator;
    row["association_start"] = association;
    row["association_order"] = "channel-major then resonator";
    row["probes_hz"] = vector_node(c.model.probes);
    row["fr_reference_hz"] = vector_node(c.model.fr);
    row["r_reference"] = vector_node(c.model.r);
    row["gain_re"] = vector_node(c.model.gain.real());
    row["gain_im"] = vector_node(c.model.gain.imag());
    row["coupling_re"] = matrix_node(c.model.coupling.real());
    row["coupling_im"] = matrix_node(c.model.coupling.imag());
    row["iq_covariance"] = matrix_node(c.model.iq_covariance);
    row["noise_source"] = c.noise_source;
    row["iq_order"] = "all I then all Q";
    row["branch_selection"] = "sweep_continuity";
    row["state_step_max"] = g.state_step_max;
    row["rank_rtol"] = c.rank_rtol;
    row["condition_max"] = c.condition_max;
    row["state_coordinates"] =
        "dr/r_ref, dfr/(2*r_ref*fr_ref), alternating by resonator";
    row["singular_values"] = vector_node(g.singular_values);
    row["state_covariance"] = matrix_node(g.covariance);
    row["noise_amplification"] = vector_node(g.noise_amplification);
    row["shared_calibration_uncertainty"] = "not_included";
    for (const auto *key :
         {"group_id", "gain_family", "noise_source", "association_order",
          "iq_order", "state_coordinates", "shared_calibration_uncertainty"})
      row[key].SetTag("tag:yaml.org,2002:str");
    for (std::size_t j = 0; j < c.resonator_ids.size(); ++j)
      row["resonator_ids"][j].SetTag("tag:yaml.org,2002:str");
    result.push_back(row);
    resonator += c.resonator_ids.size();
    association += c.channels.size() * c.resonator_ids.size();
  }
  return YAML::Dump(result);
}
} // namespace detail

namespace {
struct NativeWriter {
  int file;
  bool has_variable(const char *name) {
    int id;
    return nc_inq_varid(file, name, &id) == NC_NOERR;
  }
  void begin() {
    int status = nc_redef(file);
    if (status != NC_EINDEFINE)
      check(status);
  }
  void end() { check(nc_enddef(file)); }
  int dimension(const char *name, Index size) {
    int id;
    int status = nc_inq_dimid(file, name, &id);
    if (status == NC_EBADDIM)
      check(nc_def_dim(file, name, size, &id));
    else {
      check(status);
      std::size_t n;
      check(nc_inq_dimlen(file, id, &n));
      if (n != static_cast<std::size_t>(size))
        throw Error(ErrorCode::shape, "joint output axes changed");
    }
    return id;
  }
  int variable(const char *name, nc_type type,
               std::initializer_list<int> dims) {
    int id;
    int status = nc_inq_varid(file, name, &id);
    if (status == NC_ENOTVAR)
      check(nc_def_var(file, name, type, dims.size(), dims.begin(), &id));
    else
      check(status);
    return id;
  }
  std::optional<std::string> attribute(const char *name) {
    std::size_t size;
    int status = nc_inq_attlen(file, NC_GLOBAL, name, &size);
    if (status == NC_ENOTATT)
      return std::nullopt;
    check(status);
    std::string value(size, '\0');
    check(nc_get_att_text(file, NC_GLOBAL, name, value.data()));
    return value;
  }
  void text(int var, const char *name, const std::string &value) {
    check(nc_put_att_text(file, var, name, value.size(), value.data()));
  }
  void numbers(int var, const char *name, const std::vector<double> &value) {
    check(nc_put_att_double(file, var, name, NC_DOUBLE, value.size(),
                            value.data()));
  }
  void put(int var, const std::vector<std::size_t> &offset,
           const std::vector<std::size_t> &count, const double *values) {
    check(nc_put_vara_double(file, var, offset.data(), count.data(), values));
  }
};
} // namespace
void append_joint_timestream(int file, int sample_dimension, Index start,
                             std::span<const JointTimeStreamResult> groups) {
  NativeWriter writer{file};
  detail::append_joint(writer, sample_dimension, start, groups);
}
} // namespace kids::io
