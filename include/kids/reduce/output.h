#pragma once

/** @file
 * @brief Explicit scientific product publication step.
 * @ingroup kids_reduce
 */
/** @addtogroup kids_reduce
 * @{
 */
#include <kids/io/toltec.h>

namespace kids::reduce {
/// Main product path and optional block/channel/probe ECSV destinations.
struct DataProdOutputConfig {
  std::filesystem::path output;
  std::optional<std::filesystem::path> block_output, chan_output, probe_output;
};
/// The output step owns publication. Numerical operations never write files.
class DataProdOutput {
public:
  /// Store product destinations; construction does not publish a result.
  explicit DataProdOutput(DataProdOutputConfig config);
  /// Publish reduced NetCDF and configured axis products.
  void operator()(const io::AcquisitionInfo &, const ReducedSweep &) const;
  /// Publish fitted ECSV and configured axis products using the supplied index.
  void operator()(const io::AcquisitionInfo &, const SweepFitResult &,
                  const FitOptions &, const BlockIndex &) const;
  /// Start chunked output; append all data and explicitly call the writer's finish().
  [[nodiscard]] io::TimeStreamWriter
  timestream(const io::AcquisitionInfo &, const TimeStreamSolver &, SampleRange,
             double normalization, const BlockIndex &) const;
  /// Publish only the requested axis-table ECSV products.
  void axes(const io::AcquisitionInfo &, const BlockIndex &) const;

private:
  DataProdOutputConfig config_;
};

} // namespace kids::reduce

/** @} */
