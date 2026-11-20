#pragma once

/** @file
 * @brief Static signal views over existing Eigen arrays.
 * @ingroup kids_data
 */
/** @addtogroup kids_data
 * @{
 */
#include <kids/data/types.h>

namespace kids::reduce {
/// Borrowed signal views. The matrices must outlive the view. Eigen expressions
/// stay lazy; no allocation or runtime dispatch is introduced by this mixin.
template <class Derived> struct S21View {
  /// Borrow the in-phase matrix.
  [[nodiscard]] const auto &I() const {
    return static_cast<const Derived &>(*this).i;
  }
  /// Borrow the quadrature matrix.
  [[nodiscard]] const auto &Q() const {
    return static_cast<const Derived &>(*this).q;
  }
  /// Lazy Eigen expression for sqrt(I squared + Q squared); retains input lifetime.
  [[nodiscard]] auto amplitude() const {
    return (I().array().square() + Q().array().square()).sqrt();
  }

protected:
  static void validate(Samples i, Samples q) {
    if (i.rows() != q.rows() || i.cols() != q.cols())
      throw Error(ErrorCode::shape, "I/Q views require matching shapes");
  }
};
/// Borrowed (probe, channel) I/Q and paired frequency arrays; shapes must agree.
struct SweepView : S21View<SweepView> {
  Samples i, q, frequency_hz;
  SweepView(Samples i_, Samples q_, Samples frequency_)
      : i(i_), q(q_), frequency_hz(frequency_) {
    validate(i, q);
    if (i.rows() != frequency_hz.rows() || i.cols() != frequency_hz.cols())
      throw Error(ErrorCode::shape, "sweep frequency and I/Q shapes disagree");
  }
};
/// Borrowed (sample, channel) I/Q; construction validates matching shapes.
struct TimestreamView : S21View<TimestreamView> {
  Samples i, q;
  TimestreamView(Samples i_, Samples q_) : i(i_), q(q_) { validate(i, q); }
};
} // namespace kids::reduce

/** @} */
