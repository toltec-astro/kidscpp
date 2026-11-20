#pragma once
#include <kids/reduce/timestream.h>
#include <netcdf>
namespace kids::io {
void append_joint_timestream(
    netCDF::NcFile &file, const netCDF::NcDim &samples, reduce::Index start,
    std::span<const reduce::JointTimeStreamResult> groups);
}
