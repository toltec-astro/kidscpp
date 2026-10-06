#pragma once
#include <kids/data/acquisition.h>
#include <kids/reduce/sweep.h>
#include <kids/reduce/timestream.h>
#include <nanobind/eigen/dense.h>
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

namespace nb = nanobind;
namespace kr = kids::reduce;
using namespace nb::literals;

template <typename T>
using VectorInput = nb::ndarray<nb::numpy, const T, nb::ndim<1>, nb::c_contig, nb::device::cpu>;

template <typename T> std::span<const T> as_span(const VectorInput<T> &array) {
    return {array.data(), array.size()};
}

using MatrixInput = nb::ndarray<nb::numpy, const double, nb::ndim<2>, nb::c_contig, nb::device::cpu>;

inline Eigen::Map<const kr::Matrix> as_matrix(const MatrixInput &array) {
    return {array.data(), static_cast<kr::Index>(array.shape(0)), static_cast<kr::Index>(array.shape(1))};
}

// A Python block view owns its coordinate records and retains the incoming
// ndarray handles, which keep the original buffers alive without copying them.
// Only the binding depends on nanobind; numerical code receives kr::BlockView.
struct PythonBlockView {
    kr::BlockIndex index;
    std::vector<kr::Index> blocks, channels;
    kr::SampleRange samples;
    MatrixInput i, q;
    std::optional<MatrixInput> time;

    [[nodiscard]] kr::BlockView view() const & {
        return {index, blocks, channels, samples, as_matrix(i), as_matrix(q),
                time ? std::optional<kr::Samples>{as_matrix(*time)} : std::nullopt};
    }
    kr::BlockView view() const && = delete;
};

// Explicit owners avoid dangling views after a record/parent has been
// collected. Public records are immutable: an exported buffer can never be
// resized/replaced.
template <typename T, typename Array>
void array_property(nb::class_<T> &cls, const char *name, Array T::*member) {
    cls.def_prop_ro(name, [member](nb::handle self) {
        const auto &array = nb::cast<const T &>(self).*member;
        using Scalar = typename Array::Scalar;
        // A null pointer is interpreted as an allocation request by NumPy;
        // retain the read-only view contract even for empty Eigen arrays.
        static const Scalar empty{};
        const auto *data = array.size() ? array.data() : &empty;
        if constexpr (Array::IsVectorAtCompileTime)
            return nb::ndarray<nb::numpy, const Scalar>(data, {static_cast<std::size_t>(array.size())}, self);
        else {
            static_assert(Array::IsRowMajor);
            return nb::ndarray<nb::numpy, const Scalar>(
                data, {static_cast<std::size_t>(array.rows()), static_cast<std::size_t>(array.cols())}, self);
        }
    });
}

template <typename Table> void table_methods(nb::class_<Table> &cls) {
    cls.def("__len__", &Table::size)
        .def_prop_ro("dimension", [](const Table &) { return Table::dimension; })
        .def_prop_ro("units", [](const Table &table) {
            nb::dict result;
            table.columns([&](const char *name, const auto &, const char *unit) { result[name] = unit; });
            return result;
        });
}

void bind_records(nb::module_ &m);
