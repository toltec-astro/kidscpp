#include <ToltecTuneReport.h>
#include <cmath>
int main(int argc, char **argv) {
    if (argc != 2)
        return 1;
    ToltecTuneReport report;
    if (report.read(argv[1]) <= 0 || report.num_cols != 14 || report.labels.front() != "f_out" ||
        report.labels.back() != "interceptQ")
        return 2;
    for (const auto &row : report.data)
        if (!std::isfinite(row[0]) || !std::isfinite(row[1]))
            return 3;
    return 0;
}
