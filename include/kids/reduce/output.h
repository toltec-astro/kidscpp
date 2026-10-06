#pragma once
#include <kids/io/toltec.h>

namespace kids::reduce {
struct DataProdOutputConfig {
  std::filesystem::path output;
  std::optional<std::filesystem::path> block_output, chan_output, probe_output;
};
// The output step owns publication. Numerical operations never write files.
class DataProdOutput {
public:
  explicit DataProdOutput(DataProdOutputConfig config);
  void operator()(const io::AcquisitionInfo &, const ReducedSweep &,
                  const AcquisitionStatus &) const;
  void operator()(const io::AcquisitionInfo &, const SweepFitResult &,
                  const FitOptions &, const AcquisitionStatus &,
                  const BlockIndex &) const;
  [[nodiscard]] io::TimeStreamWriter
  timestream(const io::AcquisitionInfo &, const TimeStreamSolver &, SampleRange,
             double normalization, const BlockIndex &) const;
  void axes(const io::AcquisitionInfo &, const BlockIndex &) const;

private:
  DataProdOutputConfig config_;
};

} // namespace kids::reduce
