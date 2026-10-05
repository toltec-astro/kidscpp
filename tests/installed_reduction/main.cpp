#include <kids/reduction/acquisition.h>
int main() {
    const std::vector<double> lo{100, 100, 101, 100};
    const auto index = kids::reduction::index_sweep(lo);
    const auto status = kids::reduction::inspect_acquisition(index);
    static_assert(std::is_same_v<kids::reduction::IndexColumn::Scalar, Eigen::Index>);
    return index.block_table.size() == 2 && index.probe_axis.size() == 3 &&
                   index.probe_axis.n_samples.sum() == 4 && status.last_complete_block == 0 &&
                   status.ongoing_block == 1 && status.completed_sample_end == 3
               ? 0
               : 1;
}
