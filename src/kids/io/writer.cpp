#include "netcdf_detail.h"
#include <fstream>
#include <iomanip>
#include <locale>
#include <tula/ecsv/hdr.h>

namespace kids::io {
using namespace reduction;
using detail::check;
namespace {
void put_matrix(detail::Product &p, const char *name, const Matrix &data, int rows, int cols,
                const char *unit = nullptr) {
    int v = p.var(name, NC_DOUBLE, {rows, cols});
    if (unit) {
        p.text("units", unit, v);
    }
    p.put(v, data);
}
void put_counts(detail::Product &p, const char *name, const Counts &data, int rows, int cols) {
    int v = p.var(name, NC_INT64, {rows, cols});
    p.put_ints(v, std::span(data.data(), data.size()));
}
YAML::Node axis_metadata(const AcquisitionInfo &input, const AcquisitionIndex &index) {
    YAML::Node meta;
    meta["contract"] = std::string(contract_version);
    meta["axis_schema"] = "kids.axes/1";
    meta["axis_scope"] = "input_acquisition";
    meta["bounds"] = "half-open";
    meta["instru"] = "toltec";
    meta["source"] = input.source;
    meta["n_times"] = input.samples;
    meta["n_chans"] = input.channels.size();
    meta["n_blocks"] = index.block_table.size();
    meta["obs_type_code"] = input.obs_type;
    meta["f_lo_center"] = input.lo_center_hz;
    meta["units"]["f_lo_center"] = "Hz";
    if (input.sample_frequency_hz) {
        meta["f_smp"] = *input.sample_frequency_hz;
        meta["units"]["f_smp"] = "Hz";
    }
    for (const auto &[header, name] : {std::pair{"Header.Toltec.ObsNum", "obsnum"},
                                       {"Header.Toltec.SubObsNum", "subobsnum"},
                                       {"Header.Toltec.ScanNum", "scannum"},
                                       {"Header.Toltec.RoachIndex", "roach"},
                                       {"Header.Toltec.Master", "master_code"},
                                       {"Header.Toltec.TargSweepObsNum", "cal_obsnum"},
                                       {"Header.Toltec.TargSweepSubObsNum", "cal_subobsnum"},
                                       {"Header.Toltec.TargSweepScanNum", "cal_scannum"}}) {
        if (auto it = input.metadata.find(header); it != input.metadata.end()) {
            if (!std::isfinite(it->second) || std::trunc(it->second) != it->second ||
                it->second < 0 ||
                it->second >= static_cast<double>(std::numeric_limits<Index>::max())) {
                throw Error(ErrorCode::input, std::string("invalid integer metadata: ") + header);
            }
            meta[name] = static_cast<Index>(it->second);
        }
    }
    if (auto roach = meta["roach"]) {
        auto r = roach.as<Index>();
        if (r > 12) {
            throw Error(ErrorCode::input, "TolTEC roach must be in [0, 12]");
        }
        meta["nw"] = r;
        meta["cal_roach"] = r;
        meta["array"] = r < 7 ? 0 : r < 11 ? 1 : 2;
        meta["array_name"] = r < 7 ? "a1100" : r < 11 ? "a1400" : "a2000";
    }
    meta["missing_tone_fields"] = input.missing_tone_fields;
    return meta;
}

template <class Table>
void put_table(int parent, const char *name, const Table &table, const YAML::Node &meta) {
    validate_columns(table);
    int group, dim;
    check(nc_def_grp(parent, name, &group));
    check(nc_def_dim(group, Table::dimension, table.size(), &dim));
    for (const auto &entry : meta) {
        auto key = entry.first.as<std::string>();
        auto text = entry.second.IsScalar() ? entry.second.Scalar() : YAML::Dump(entry.second);
        // Preserve scalar metadata types; maps/sequences remain YAML attributes.
        try {
            auto number = entry.second.as<double>();
            check(nc_put_att_double(group, NC_GLOBAL, key.c_str(), NC_DOUBLE, 1, &number));
        } catch (const YAML::Exception &) {
            check(nc_put_att_text(group, NC_GLOBAL, key.c_str(), text.size(), text.data()));
        }
    }
    table.columns([&](const char *name, const auto &column, const char *unit) {
        using Scalar = typename std::decay_t<decltype(column)>::Scalar;
        constexpr bool floating = std::is_floating_point_v<Scalar>;
        constexpr bool boolean = std::is_same_v<Scalar, bool>;
        int var;
        check(nc_def_var(group, name,
                         floating  ? NC_DOUBLE
                         : boolean ? NC_UBYTE
                                   : NC_INT64,
                         1, &dim, &var));
        if (*unit) {
            check(nc_put_att_text(group, var, "units", std::char_traits<char>::length(unit), unit));
        }
        if (column.size()) {
            if constexpr (floating) {
                check(nc_put_var_double(group, var, column.data()));
            } else if constexpr (boolean) {
                std::vector<unsigned char> values(column.data(), column.data() + column.size());
                check(nc_put_var_uchar(group, var, values.data()));
            } else {
                std::vector<long long> values(column.data(), column.data() + column.size());
                check(nc_put_var_longlong(group, var, values.data()));
            }
        }
    });
}
void put_axes(detail::Product &p, const AcquisitionInfo &input, const AcquisitionIndex &index) {
    validate_index(index);
    auto meta = axis_metadata(input, index);
    int group;
    check(nc_def_grp(p.file.id, "blocks", &group));
    put_table(group, "index", index.block_table, meta);
    put_table(group, "chan", index.chan_axis, meta);
    put_table(group, "probe", index.probe_axis, meta);
}
} // namespace

struct TimeStreamWriter::Impl {
    detail::Product product;
    SampleRange range;
    Index next;
    std::size_t channels, time_fields;
    int x, r, flags, time{-1}, sample;
    bool finished{false};
    Impl(const std::filesystem::path &path, const AcquisitionInfo &input,
         const PreparedCalibration &cal, SampleRange selected, double norm,
         const AcquisitionIndex *axes)
        : product(path), range(selected), next(selected.begin), channels(cal.channels()),
          time_fields(input.time_fields) {
        if (range.begin < 0 || range.end < range.begin || range.end > input.samples ||
            channels == 0) {
            throw Error(ErrorCode::selection, "invalid output sample/channel selection");
        }
        (void)select_channels(input.channels, cal.calibration().channels);
        if (!std::isfinite(norm) || norm <= 0) {
            throw Error(ErrorCode::normalization, "invalid output normalization");
        }
        auto &p = product;
        p.common(input, "SolvedTimeStream");
        if (axes) {
            put_axes(p, input, *axes);
        }
        p.text("calibration_source", cal.calibration().source);
        p.text("model", "S21WithGainLinTrend");
        p.number("iq_normalization", norm);
        p.number("sample_start", range.begin);
        p.number("sample_end", range.end);
        if (cal.calibration().accumlen) {
            p.number("calibration_accumlen", *cal.calibration().accumlen);
        }
        if (input.sample_frequency_hz) {
            p.number("f_smp", *input.sample_frequency_hz);
        }
        int rows = p.dim("sample", range.size()), cols = p.dim("chan", channels);
        x = p.var("x", NC_DOUBLE, {rows, cols});
        r = p.var("r", NC_DOUBLE, {rows, cols});
        flags = p.var("flags", NC_UBYTE, {rows, cols});
        p.text("flag_meanings", "nonfinite_input singular_response nonfinite_output invalid_calibration", flags);
        const unsigned char masks[]{1, 2, 4, 8};
        check(nc_put_att_uchar(p.file.id, flags, "flag_masks", NC_UBYTE, 4, masks));
        p.text("units", "1", x);
        p.text("units", "1", r);
        sample = p.var("sample_index", NC_INT64, {rows});
        p.put_ints(p.var("chan", NC_INT64, {cols}), cal.calibration().channels);
        const auto quality = p.var("calibration_flags", NC_UBYTE, {cols});
        check(nc_put_var_uchar(p.file.id, quality, cal.flags().data()));
        p.text("flag_meanings", "nonphysical_model unusable_model", quality);
        const unsigned char quality_masks[]{1, 2};
        check(nc_put_att_uchar(p.file.id, quality, "flag_masks", NC_UBYTE, 2, quality_masks));
        if (!cal.calibration().fit_flags.empty()) {
            p.put_ints(p.var("fit_flag", NC_INT64, {cols}),
                       std::span(cal.calibration().fit_flags));
        }
        auto put_cal = [&](const char *name, const Eigen::VectorXd &data,
                           const char *units = nullptr) {
            int v = p.var(name, NC_DOUBLE, {cols});
            if (units) {
                p.text("units", units, v);
            }
            check(nc_put_var_double(p.file.id, v, data.data()));
        };
        put_cal("f_in", cal.calibration().f_in_hz, "Hz");
        if (cal.calibration().f_out_hz.size()) put_cal("f_out", cal.calibration().f_out_hz, "Hz");
        for (std::size_t n = 0; n < 11; ++n) {
            put_cal(std::string(S21WithGainLinTrend::parameter_names[n]).c_str(),
                    cal.calibration().parameters.col(n), (n == 0 || n == 3) ? "Hz" : nullptr);
        }
        if (time_fields) {
            time = p.var("time_values", NC_DOUBLE, {rows, p.dim("time_field", time_fields)});
            p.text("source_variable", input.time_variable, time);
        }
    }
};
TimeStreamWriter::TimeStreamWriter(const std::filesystem::path &path, const AcquisitionInfo &input,
                                   const PreparedCalibration &calibration, SampleRange range,
                                   double normalization, const AcquisitionIndex *axes)
    : impl_(std::make_unique<Impl>(path, input, calibration, range, normalization, axes)) {}
TimeStreamWriter::~TimeStreamWriter() = default;
void TimeStreamWriter::append(Index start, const SolvedTimeStream &s, Samples time) {
    auto &o = *impl_;
    if (o.finished || start != o.next || s.x.rows() > o.range.end - start ||
        s.x.cols() != static_cast<Eigen::Index>(o.channels) || s.r.rows() != s.x.rows() ||
        s.r.cols() != s.x.cols() || s.flags.rows() != s.x.rows() || s.flags.cols() != s.x.cols() ||
        time.rows() != s.x.rows() || time.cols() != static_cast<Eigen::Index>(o.time_fields)) {
        throw Error(ErrorCode::shape, "output chunks must be contiguous and have matching shapes");
    }
    if (s.x.rows() == 0) {
        return;
    }
    const std::size_t offset[]{static_cast<std::size_t>(start - o.range.begin), 0};
    const std::size_t count[]{static_cast<std::size_t>(s.x.rows()), o.channels};
    int f = o.product.file.id;
    check(nc_put_vara_double(f, o.x, offset, count, s.x.data()));
    check(nc_put_vara_double(f, o.r, offset, count, s.r.data()));
    check(nc_put_vara_uchar(f, o.flags, offset, count, s.flags.data()));
    std::vector<long long> samples(s.x.rows());
    std::iota(samples.begin(), samples.end(), start);
    check(nc_put_vara_longlong(f, o.sample, offset, count, samples.data()));
    if (o.time >= 0) {
        const std::size_t tc[]{static_cast<std::size_t>(s.x.rows()), o.time_fields};
        Matrix contiguous = time;
        check(nc_put_vara_double(f, o.time, offset, tc, contiguous.data()));
    }
    o.next += s.x.rows();
}
void TimeStreamWriter::finish() {
    auto &o = *impl_;
    if (o.finished || o.next != o.range.end) {
        throw Error(ErrorCode::input, "cannot publish incomplete or already finished timestream");
    }
    o.product.finish();
    o.finished = true;
}

std::string status_yaml(const AcquisitionInfo &info, const AcquisitionStatus &status) {
    YAML::Node out;
    out["schema"] = "kids.acquisition-status/1";
    out["source"] = info.source;
    out["acquisition_dimension"] = info.acquisition_dimension;
    out["acquisition_unlimited"] = info.acquisition_unlimited;
    out["sample_end"] = status.samples.end;
    out["tone_header_slots"] = info.tone_header_slots;
    out["completed_sample_end"] = status.completed_sample_end;
    auto optional = [&](const char *name, auto value) {
        if (value) out[name] = *value;
        else out[name] = YAML::Null;
    };
    optional("last_complete_block", status.last_complete_block);
    optional("ongoing_block", status.ongoing_block);
    optional("last_complete_probe", status.last_complete_probe);
    optional("ongoing_probe", status.ongoing_probe);
    out["blocks"] = YAML::Node(YAML::NodeType::Sequence);
    for (const auto &block : status.blocks) {
        YAML::Node b;
        b["block"] = block.block;
        b["data_kind"] = block.data_kind;
        b["sample_start"] = block.samples.begin;
        b["sample_end"] = block.samples.end;
        b["state"] = block.complete() ? "complete" : "ongoing";
        b["completion_source"] = block.completion == CompletionSource::caller ? "caller"
                                 : block.completion == CompletionSource::next_block ? "next_block"
                                 : block.completion == CompletionSource::sample_coverage_heuristic
                                     ? "sample_coverage_heuristic" : "unconfirmed";
        if (block.expected_samples_present) b["expected_samples_present"] = *block.expected_samples_present;
        else b["expected_samples_present"] = YAML::Null;
        if (block.sweep_coverage) {
            const auto &c = *block.sweep_coverage;
            auto coverage = b["sweep_coverage"];
            coverage["received_samples"] = block.samples.size();
            coverage["expected_samples"] = c.expected_samples;
            coverage["received_fraction"] = c.received_fraction;
            coverage["completion_threshold"] = c.completion_threshold;
            coverage["likely_complete"] = c.likely_complete;
            coverage["expected_probes"] = c.expected_probes;
            coverage["observed_probes"] = c.observed_probes;
            coverage["short_probes"] = c.short_probes;
            coverage["absent_probes"] = c.absent_probes;
        }
        out["blocks"].push_back(b);
    }
    if (status.packet_check) {
        const auto &check = *status.packet_check;
        auto packets = out["packet_check"];
        packets["scope"] = "within_probe";
        packets["missing_packet_ids"] = check.missing_packet_ids;
        packets["duplicates"] = check.duplicates;
        packets["backwards"] = check.backwards;
        packets["gaps"] = YAML::Node(YAML::NodeType::Sequence);
        for (const auto &gap : check.gaps) {
            YAML::Node g;
            g["sample"] = gap.sample;
            g["probe"] = gap.probe;
            g["previous"] = gap.previous;
            g["current"] = gap.current;
            g["missing_packet_ids"] = gap.missing_packet_ids;
            g["kind"] = gap.kind == PacketGapKind::missing ? "missing"
                      : gap.kind == PacketGapKind::duplicate ? "duplicate" : "backward";
            packets["gaps"].push_back(g);
        }
    } else out["packet_check"] = YAML::Null;
    return YAML::Dump(out);
}

void write_sweep(const std::filesystem::path &path, const AcquisitionInfo &input,
                 const ReducedSweep &s, const AcquisitionStatus *status) {
    const auto rows = static_cast<Eigen::Index>(s.plan.bins.size()),
               cols = static_cast<Eigen::Index>(s.plan.channels.size());
    if (!rows || !cols) {
        throw Error(ErrorCode::shape, "cannot write an empty reduced sweep");
    }
    for (const auto *m : {&s.i, &s.q, &s.frequency_hz}) {
        if (m->rows() != rows || m->cols() != cols) {
            throw Error(ErrorCode::shape, "invalid reduced sweep shape");
        }
    }
    for (const auto *m : {&s.finite_i, &s.finite_q}) {
        if (m->rows() != rows || m->cols() != cols) {
            throw Error(ErrorCode::shape, "invalid sweep counts");
        }
    }
    if (s.acquired.size() != static_cast<std::size_t>(rows)) {
        throw Error(ErrorCode::shape, "invalid acquired counts");
    }
    if ((s.std_i.size() && (s.std_i.rows() != rows || s.std_i.cols() != cols)) ||
        (s.std_q.size() && (s.std_q.rows() != rows || s.std_q.cols() != cols)) ||
        s.std_i.size() != s.std_q.size()) {
        throw Error(ErrorCode::shape, "invalid sweep uncertainty shape");
    }
    detail::Product p(path);
    p.common(input, "ReducedSweep");
    if (status) p.text("acquisition_status", status_yaml(input, *status));
    p.text("grouping", s.plan.grouping == SweepGrouping::frequency ? "frequency" : "dwell");
    p.text("uncertainty", "population standard deviation, ddof=0; nonfinite values propagate");
    p.number("f_lo_center", input.lo_center_hz);
    auto bin = p.dim("bin", rows), channel = p.dim("chan", cols);
    p.put_ints(p.var("chan", NC_INT64, {channel}), s.plan.channels);
    put_matrix(p, "i", s.i, bin, channel);
    put_matrix(p, "q", s.q, bin, channel);
    put_matrix(p, "frequency_hz", s.frequency_hz, bin, channel, "Hz");
    if (s.std_i.size()) {
        put_matrix(p, "std_i", s.std_i, bin, channel);
        put_matrix(p, "std_q", s.std_q, bin, channel);
    }
    put_counts(p, "finite_i", s.finite_i, bin, channel);
    put_counts(p, "finite_q", s.finite_q, bin, channel);
    p.put_ints(p.var("acquired", NC_INT64, {bin}), s.acquired);
    std::vector<std::int64_t> blocks, bin_id, probe_id;
    for (std::size_t b = 0; b < s.plan.bins.size(); ++b) {
        blocks.push_back(s.plan.bins[b].block);
        for (auto probe : s.plan.bins[b].probes) {
            bin_id.push_back(b);
            probe_id.push_back(probe);
        }
    }
    p.put_ints(p.var("bin_block", NC_INT64, {bin}), blocks);
    auto membership = p.dim("membership", bin_id.size());
    p.put_ints(p.var("membership_bin", NC_INT64, {membership}), bin_id);
    p.put_ints(p.var("membership_probe", NC_INT64, {membership}), probe_id);
    put_axes(p, input, s.plan.index);
    p.finish();
}

void write_axis_ecsv(const std::filesystem::path &path, const AcquisitionInfo &input,
                     const AcquisitionIndex &index, AxisTable which) {
    validate_index(index);
    auto write = [&](const auto &table) {
        validate_columns(table);
        YAML::Node header;
        header["meta"] = axis_metadata(input, index);
        header["meta"]["row_dimension"] = std::string(std::decay_t<decltype(table)>::dimension);
        header["delimiter"] = " ";
        table.columns([&](const char *name, const auto &column, const char *unit) {
            using Scalar = typename std::decay_t<decltype(column)>::Scalar;
            // Eigen::Index is an in-memory indexing policy. On-disk indices
            // are always int64, independently of EIGEN_DEFAULT_DENSE_INDEX_TYPE.
            using Wire =
                std::conditional_t<std::is_integral_v<Scalar> && !std::is_same_v<Scalar, bool>,
                                   std::int64_t, Scalar>;
            auto col = tula::ecsv::make_column_node<Wire>(name);
            if (*unit) {
                col["unit"] = unit;
            }
            header["datatype"].push_back(col);
        });
        detail::Publication product(path);
        std::ofstream out(product.temporary, std::ios::out | std::ios::noreplace);
        if (!out) {
            throw Error(ErrorCode::input, "cannot create ECSV temporary file");
        }
        product.owns_temporary = true;
        out.imbue(std::locale::classic());
        out << std::setprecision(std::numeric_limits<double>::max_digits10);
        tula::ecsv::spec::dump_yaml_header(out, header);
        bool first = true;
        table.columns([&](const char *name, const auto &, const char *) {
            out << (std::exchange(first, false) ? "" : " ") << name;
        });
        out << '\n';
        for (Index row = 0; row < table.size(); ++row) {
            first = true;
            table.columns([&](const char *, const auto &column, const char *) {
                out << (std::exchange(first, false) ? "" : " ") << column(row);
            });
            out << '\n';
        }
        out.close();
        if (!out) {
            throw Error(ErrorCode::input, "cannot write ECSV table");
        }
        product.finish();
    };
    switch (which) {
    case AxisTable::block:
        return write(index.block_table);
    case AxisTable::chan:
        return write(index.chan_axis);
    case AxisTable::probe:
        return write(index.probe_axis);
    }
    throw Error(ErrorCode::input, "unknown axis table");
}
} // namespace kids::io
