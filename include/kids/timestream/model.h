#pragma once
#include <tula/enum.h>
#include <kids/model/gainlintrend.h>
namespace kids {
TULA_ENUM(CalibrationModel, int, S21WithGainLinTrend);
template <CalibrationModel> struct CalibrationModelTraits;
template <> struct CalibrationModelTraits<CalibrationModel::S21WithGainLinTrend>
    : reduce::S21WithGainLinTrend {};
} // namespace kids
