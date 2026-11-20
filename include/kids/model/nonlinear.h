#pragma once
#include <cmath>
#include <limits>
#include <string_view>
#include <utility>
#include <algorithm>

namespace kids::reduce {
/// Stationary softening response y=y0+a/(1+4y²) on a declared stable branch.
inline std::pair<double,double> stationary_detuning(double y0, double a, std::string_view branch) {
  const auto nan = std::numeric_limits<double>::quiet_NaN();
  if (!std::isfinite(y0) || !std::isfinite(a) || a < 0 || (branch == "unique" && a > .75))
    return {nan,nan};
  if (a == 0) return {y0,1.};
  const auto slope = [a](double y) { const auto q=1+4*y*y; return 1+8*a*y/(q*q); };
  auto low=y0, high=y0+a;
  if (a > 4/(3*std::sqrt(3.))) {
    const auto bisect=[&](double l,double h) {
      const auto sign=slope(l)>0;
      for (int i=0;i<100;++i) { const auto mid=(l+h)/2; if ((slope(mid)>0)==sign) l=mid; else h=mid; }
      return (l+h)/2;
    };
    const auto middle=-1/(2*std::sqrt(3.));
    const auto left=bisect(-a-1,middle),right=bisect(middle,0);
    const auto turn=branch=="increasing" ? left:right;
    const auto threshold=turn-a/(1+4*turn*turn);
    const auto lower=branch=="increasing" ? y0<threshold:y0<=threshold;
    if (lower) high=std::min(high,left); else low=std::max(low,right);
  }
  double y=std::clamp(y0+a/(1+4*y0*y0),low,high);
  for (int i=0;i<60;++i) {
    const auto residual=y-y0-a/(1+4*y*y);
    if (std::abs(residual)<=2e-14*(1+std::abs(y0))) return {y,slope(y)};
    if (residual>0) high=y; else low=y;
    const auto trial=y-residual/slope(y);
    y=trial>=low && trial<=high ? trial:(low+high)/2;
  }
  return {nan,nan};
}
}
