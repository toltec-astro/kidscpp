#pragma once
#include <tula/enum.h>
#include <kids/model/gainlintrend.h>
#include <kids/model/physical.h>
namespace kids {
TULA_ENUM(CalibrationModel, int, S21WithGainLinTrend, KidsSweepWithAffineGain, KidsSweepWithDelayGain);
template <CalibrationModel> struct CalibrationModelTraits;
template <> struct CalibrationModelTraits<CalibrationModel::S21WithGainLinTrend>
    : reduce::S21WithGainLinTrend {};
template <> struct CalibrationModelTraits<CalibrationModel::KidsSweepWithAffineGain>
    : reduce::KidsSweepWithAffineGain {};
template <> struct CalibrationModelTraits<CalibrationModel::KidsSweepWithDelayGain>
    : reduce::KidsSweepWithDelayGain {};
} // namespace kids
