#pragma once
#include <tula/enum.h>
#include <kids/reduction/model.h>
namespace kids {
TULA_ENUM(CalibrationModel, int, S21WithGainLinTrend);
template <CalibrationModel> struct CalibrationModelTraits;
template <> struct CalibrationModelTraits<CalibrationModel::S21WithGainLinTrend>
    : reduction::S21WithGainLinTrend {};
} // namespace kids
