#include "netcdf_detail.h"
#include "model_schema_detail.h"
#include <charconv>
#include <atomic>
#include <csv_parser/parser.hpp>
#include <fstream>
#include <numbers>
#include <tula/ecsv/hdr.h>
#include <unordered_map>

namespace kids::io {
using namespace reduce;
using detail::check;

namespace {
std::atomic<std::uint64_t> next_source_token{1};
std::uint32_t fit_flag(double value) {
    if (!std::isfinite(value) || value < 0 || std::trunc(value) != value ||
        value > std::numeric_limits<std::uint32_t>::max()) {
        throw Error(ErrorCode::model_params, "fit flag must be a nonnegative uint32 value");
    }
    return static_cast<std::uint32_t>(value);
}
} // namespace

struct ToltecAcquisition::Impl {
    detail::NcFile file;
    AcquisitionInfo info;
    const std::uint64_t source_token = next_source_token.fetch_add(1, std::memory_order_relaxed);
    int i, q;
    std::optional<Index> sweep_count(const char *name) const {
        if (!file.maybe_var(name)) return {};
        const auto value = file.scalar(name);
        if (!std::isfinite(value) || value <= 0 || std::trunc(value) != value ||
            value >= static_cast<double>(std::numeric_limits<Index>::max()))
            throw Error(ErrorCode::input, std::string("invalid sweep count: ") + name);
        return static_cast<Index>(value);
    }
    explicit Impl(const std::filesystem::path &path) : file(path) {
        i = file.var("Data.Toltec.Is");
        q = file.var("Data.Toltec.Qs");
        const auto shape = file.shape(i);
        if (shape.size() != 2 || shape != file.shape(q) || shape[1] == 0) {
            throw Error(ErrorCode::shape, "I/Q must have matching (sample, channel) "
                                          "dimensions and nonzero channels");
        }
        info.samples = shape[0];
        int dims[2], qdims[2], unlimited_count;
        check(nc_inq_vardimid(file.id, i, dims));
        check(nc_inq_vardimid(file.id, q, qdims));
        if (dims[0] != qdims[0] || dims[1] != qdims[1])
            throw Error(ErrorCode::shape, "I/Q must share acquisition and channel dimensions");
        auto sample_axis = [&](int v, std::size_t rank) {
            const auto s = file.shape(v);
            std::vector<int> coordinates(s.size());
            check(nc_inq_vardimid(file.id, v, coordinates.data()));
            if (s.size() != rank || coordinates[0] != dims[0])
                throw Error(ErrorCode::shape, "sample coordinates must share the I/Q acquisition dimension");
            return s;
        };
        for (const auto *name : {"Data.Toltec.LoFreq", "Data.Toltec.SampleType"})
            if (const auto v = file.maybe_var(name)) (void)sample_axis(*v, 1);
        char dimension_name[NC_MAX_NAME + 1];
        check(nc_inq_dimname(file.id, dims[0], dimension_name));
        info.acquisition_dimension = dimension_name;
        check(nc_inq_unlimdims(file.id, &unlimited_count, nullptr));
        std::vector<int> unlimited(unlimited_count);
        if (unlimited_count) check(nc_inq_unlimdims(file.id, nullptr, unlimited.data()));
        if (unlimited_count > 1 || (unlimited_count == 1 && unlimited.front() != dims[0]))
            throw Error(ErrorCode::shape, "TolTEC input must have at most one unlimited acquisition dimension");
        info.acquisition_unlimited = unlimited_count == 1;
        if (auto tones = file.maybe_var("Header.Toltec.ToneFreq")) {
            const auto ts = file.shape(*tones);
            if (ts.size() == 1) info.tone_header_slots = 1;
            else if (ts.size() == 2) info.tone_header_slots = ts[0];
        }
        info.channels.resize(shape[1]);
        std::iota(info.channels.begin(), info.channels.end(), Index{0});
        const auto kind = file.scalar("Header.Toltec.ObsType");
        if (!std::isfinite(kind) || kind < 0 || kind > 4 || std::trunc(kind) != kind) {
            throw Error(ErrorCode::input, "unsupported TolTEC ObsType");
        }
        info.obs_type = static_cast<int>(kind);
        if (info.obs_type >= 2) {
            info.sweep_steps = sweep_count("Header.Toltec.NumSweepSteps");
            info.samples_per_step = sweep_count("Header.Toltec.NumSamplesPerSweepStep");
        }
        info.lo_center_hz = file.frequency("Header.Toltec.LoCenterFreq");
        if (!std::isfinite(info.lo_center_hz) || info.lo_center_hz <= 0) {
            throw Error(ErrorCode::frequency, "LO center must be positive finite Hz");
        }
        info.source = std::filesystem::absolute(path).string();
        for (const auto *name :
             {"Header.Toltec.ObsNum", "Header.Toltec.SubObsNum", "Header.Toltec.ScanNum",
              "Header.Toltec.RoachIndex", "Header.Toltec.Master", "Header.Toltec.AccumLen",
              "Header.Toltec.SampleFreq", "Header.Toltec.TargSweepObsNum",
              "Header.Toltec.TargSweepSubObsNum", "Header.Toltec.TargSweepScanNum"}) {
            if (file.maybe_var(name)) {
                info.metadata.emplace(name, file.scalar(name));
            }
        }
        for (const auto &[header, field] : {std::pair{"Header.Toltec.ToneAmp", "tone_amp"},
                                            {"Header.Toltec.ToneMask", "tone_mask"},
                                            {"Header.Toltec.TonePhase", "tone_phase"}}) {
            if (!file.maybe_var(header)) {
                info.missing_tone_fields.emplace_back(field);
            }
        }
        if (info.metadata.contains("Header.Toltec.AccumLen")) {
            info.accumlen = info.metadata.at("Header.Toltec.AccumLen");
        }
        if (file.maybe_var("Header.Toltec.SampleFreq")) {
            info.sample_frequency_hz = file.frequency("Header.Toltec.SampleFreq");
        }
        for (auto *name : {"Data.Toltec.Ts", "Data.Toltec.Xs"}) {
            if (auto v = file.maybe_var(name)) {
                auto s = sample_axis(*v, 2);
                if (!s[1]) {
                    throw Error(ErrorCode::shape, "invalid time axis shape");
                }
                info.time_variable = name;
                info.time_fields = s[1];
                break;
            }
        }
    }
};
ToltecAcquisition::ToltecAcquisition(const std::filesystem::path &path)
    : impl_(std::make_unique<Impl>(path)) {}
ToltecAcquisition::~ToltecAcquisition() = default;
ToltecAcquisition::ToltecAcquisition(ToltecAcquisition &&) noexcept = default;
ToltecAcquisition &ToltecAcquisition::operator=(ToltecAcquisition &&) noexcept = default;
const AcquisitionInfo &ToltecAcquisition::info() const noexcept { return impl_->info; }
void ToltecAcquisition::refresh() {
    impl_ = std::make_unique<Impl>(std::filesystem::path(info().source));
}
BlockIndex ToltecAcquisition::identify_blocks(const AcquisitionOptions &options) const {
    if (!options.include_channel_axis && options.tone_block)
        throw Error(ErrorCode::selection, "tone block selection requires channel-axis projection");
    auto axes = options.include_channel_axis
                    ? index(options.indexing, options.explicit_blocks, options.tone_block)
                    : sample_index(options.indexing, options.explicit_blocks);
    axes.status = status(axes, options.completion);
    return axes;
}
SampleChunk ToltecAcquisition::read(SampleRange range, std::span<const Index> channels) const {
    if (range.begin < 0 || range.end < range.begin || range.end > info().samples)
        throw Error(ErrorCode::selection, "sample range is outside the acquisition extent");
    const auto &f = impl_->file;
    auto columns = select_channels(info().channels, channels);
    SampleChunk result;
    auto select = [&](int v) -> Matrix {
        auto all = f.rows(v, range);
        if (std::ranges::equal(columns, info().channels)) {
            return all;
        }
        Matrix out(all.rows(), columns.size());
        for (std::size_t c = 0; c < columns.size(); ++c) {
            out.col(c) = all.col(columns[c]);
        }
        return out;
    };
    result.i = select(impl_->i);
    result.q = select(impl_->q);
    if (info().time_fields) {
        result.time = f.rows(f.var(info().time_variable.c_str()), range);
    } else {
        result.time.resize(range.size(), 0);
    }
    return result;
}
BlockData ToltecAcquisition::read_blocks(const BlockIndex &index,
        std::span<const Index> blocks, std::span<const Index> channels,
        std::optional<SampleRange> samples) const {
    if (index.source_token != impl_->source_token || index.samples != SampleRange{0, info().samples})
        throw Error(ErrorCode::selection, "block index belongs to another acquisition or an earlier refresh");
    auto selected = select_blocks(index, blocks);
    auto range = block_sample_range(index, selected);
    if (samples) {
        if (samples->begin < range.begin || samples->end > range.end || samples->end < samples->begin)
            throw Error(ErrorCode::selection, "sample range is outside selected blocks");
        range = *samples;
    }
    auto raw = read(range, channels);
    BlockData result{index, std::move(selected),
            channels.empty() ? info().channels : std::vector<Index>(channels.begin(), channels.end()),
            range, std::move(raw.i), std::move(raw.q), std::move(raw.time)};
    validate_block_data(result);
    return result;
}
BlockData ToltecAcquisition::read_block(const BlockIndex &index, Index block,
        std::span<const Index> channels, std::optional<SampleRange> samples) const {
    return read_blocks(index, std::span<const Index>(&block, 1), channels, samples);
}
std::vector<double> ToltecAcquisition::lo_hz() const {
    auto &f = impl_->file;
    int v = f.var("Data.Toltec.LoFreq");
    auto shape = f.shape(v);
    if (shape.size() != 1 || shape[0] < static_cast<std::size_t>(info().samples)) {
        throw Error(ErrorCode::shape, "LO axis must have one value per sample");
    }
    std::vector<double> lo(info().samples);
    if (!lo.empty()) {
        const std::size_t start = 0, count = lo.size();
        check(nc_get_vara_double(f.id, v, &start, &count, lo.data()));
        f.decode(v, lo);
    }
    const auto factor = detail::hz_factor(f.units(v));
    for (auto &value : lo) {
        value *= factor;
    }
    return lo;
}
std::optional<std::vector<std::uint32_t>> ToltecAcquisition::packet_counts() const {
    // Tlaloc records PacketCount at Ts column 3, as uint32 bits in NC_INT.
    if (info().time_variable != "Data.Toltec.Ts" || info().time_fields < 4) return {};
    auto &f = impl_->file;
    const auto v = f.var("Data.Toltec.Ts");
    nc_type type;
    check(nc_inq_vartype(f.id, v, &type));
    if (type != NC_INT && type != NC_UINT && type != NC_INT64 && type != NC_UINT64)
        throw Error(ErrorCode::input, "packet counter requires integer Ts storage");
    if (f.attribute(v, "scale_factor") || f.attribute(v, "add_offset"))
        throw Error(ErrorCode::input, "packed timestamp counters are not supported");
    std::vector<long long> values(info().samples);
    if (!values.empty()) {
        const std::size_t start[]{0, 3}, count[]{values.size(), 1};
        check(nc_get_vara_longlong(f.id, v, start, count, values.data()));
    }
    std::vector<std::uint32_t> result;
    result.reserve(values.size());
    for (const auto value : values) {
        if (value < std::numeric_limits<std::int32_t>::min() ||
            value > std::numeric_limits<std::uint32_t>::max())
            throw Error(ErrorCode::input, "packet counter is outside the uint32 bit pattern range");
        result.push_back(static_cast<std::uint32_t>(value));
    }
    return result;
}
Matrix ToltecAcquisition::tone_hz() const {
    auto &f = impl_->file;
    int v = f.var("Header.Toltec.ToneFreq");
    auto shape = f.shape(v);
    if (shape.size() == 1) {
        shape.insert(shape.begin(), 1);
    }
    if (shape.size() != 2 || shape[1] != info().channels.size()) {
        throw Error(ErrorCode::shape, "tone frequencies must be (block, channel)");
    }
    Matrix tones(shape[0], shape[1]);
    f.read(v, {tones.data(), static_cast<std::size_t>(tones.size())});
    tones *= detail::hz_factor(f.units(v));
    return tones;
}
BlockIndex ToltecAcquisition::sample_index(IndexOptions options,
                                            std::span<const SampleRange> explicit_blocks) const {
    auto &f = impl_->file;
    if (options.sample_origin != 0) {
        throw Error(ErrorCode::selection, "file sample coordinates start at zero");
    }
    options.f_lo_center = info().lo_center_hz;
    const Index default_kind = info().obs_type < 2 ? 8 : Index{1} << (info().obs_type - 2);
    std::vector<double> types(info().samples, info().obs_type < 2 ? 0 : 1);
    if (auto v = f.maybe_var("Data.Toltec.SampleType")) {
        const auto shape = f.shape(*v);
        if (shape.size() != 1 || shape[0] < types.size())
            throw Error(ErrorCode::shape, "sample type must use the acquisition dimension");
        if (!types.empty()) {
            const std::size_t start = 0, count = types.size();
            check(nc_get_vara_double(f.id, *v, &start, &count, types.data()));
            f.decode(*v, types);
        }
    }
    std::vector<Index> kinds(types.size());
    for (std::size_t s = 0; s < types.size(); ++s) {
        if (types[s] == 0) kinds[s] = 8;
        else if (types[s] == 1) kinds[s] = default_kind == 8 ? 7 : default_kind;
        else if (types[s] == 2) kinds[s] = 4;
        else throw Error(ErrorCode::input, "unknown or unwritten TolTEC sample type in acquisition");
    }
    // Inspect every LO value: matching endpoints can conceal interior probes.
    // The legacy constant-LO fallback must never invent sweep frequencies just
    // because a mixed file's global ObsType says timestream.
    const bool sweep = info().obs_type >= 2 ||
                       std::ranges::any_of(kinds, [](Index kind) { return kind & 7; });
    auto lo = f.maybe_var("Data.Toltec.LoFreq") ? lo_hz()
              : !sweep ? std::vector<double>(info().samples, info().lo_center_hz)
                       : throw Error(ErrorCode::frequency, "sweep requires LO samples");
    std::vector<SampleRange> ranges(explicit_blocks.begin(), explicit_blocks.end());
    if (ranges.empty() && !lo.empty()) {
        Index start = 0;
        for (Index s = 1; s < info().samples; ++s) {
            if (types[s] != types[s - 1] ||
                (options.split_resets && (kinds[s] & 7) && lo[s] < lo[s - 1])) {
                ranges.push_back({start, s});
                start = s;
            }
        }
        ranges.push_back({start, info().samples});
    }
    auto result = index_sweep(lo, options, ranges);
    result.source_token = impl_->source_token;
    for (Index b = 0; b < result.block_table.size(); ++b) {
        const auto samples = result.block_table[b].samples;
        const auto kind = kinds[samples.begin];
        for (auto s = samples.begin; s < samples.end; ++s)
            if (kinds[s] != kind)
                throw Error(ErrorCode::selection, "explicit block crosses a data-kind transition");
        result.block_table.data_kind(b) = kind;
    }
    return result;
}
BlockIndex ToltecAcquisition::index(IndexOptions options,
                                     std::span<const SampleRange> explicit_blocks,
                                     std::optional<Index> tone_block) const {
    auto &f = impl_->file;
    auto result = sample_index(options, explicit_blocks);
    auto tones = tone_hz();
    const Index nb = result.block_table.size(), nc = info().channels.size();
    const bool single_block = info().obs_type < 2;
    if (single_block && tones.rows() != 1 && !tone_block) {
        throw Error(ErrorCode::selection, "multiple tone blocks: specify --tone-block");
    }
    if ((!single_block && (tones.rows() < nb || tone_block)) ||
        (tone_block && (*tone_block < 0 || *tone_block >= tones.rows()))) {
        throw Error(ErrorCode::shape, "tone blocks do not match acquisition index");
    }
    auto tone_property = [&](const char *name, double missing) -> Matrix {
        auto v = f.maybe_var(name);
        if (!v) {
            return Matrix::Constant(tones.rows(), nc, missing);
        }
        auto shape = f.shape(*v);
        if (shape.size() == 1) {
            shape.insert(shape.begin(), 1);
        }
        if (shape != std::vector<std::size_t>{static_cast<std::size_t>(tones.rows()),
                                              static_cast<std::size_t>(nc)}) {
            throw Error(ErrorCode::shape, std::string("tone property shape mismatch: ") + name);
        }
        Matrix values(tones.rows(), nc);
        f.read(*v, {values.data(), static_cast<std::size_t>(values.size())});
        return values;
    };
    auto mask = tone_property("Header.Toltec.ToneMask", 1);
    // Missing amplitudes are unknown, not unit gain. The Python mapper also
    // defaults an absent phase to zero and an absent mask to all enabled.
    auto amp = tone_property("Header.Toltec.ToneAmp", std::numeric_limits<double>::quiet_NaN());
    auto phase = tone_property("Header.Toltec.TonePhase", 0);
    if (auto v = f.maybe_var("Header.Toltec.TonePhase")) {
        auto units = f.units(*v);
        if (units == "deg" || units == "degree") {
            phase *= std::numbers::pi / 180;
        } else if (!units.empty() && units != "rad" && units != "radian") {
            throw Error(ErrorCode::input, "unsupported tone phase unit: " + units);
        }
    }
    if (nb && nc > std::numeric_limits<Index>::max() / nb) {
        throw Error(ErrorCode::shape, "channel axis exceeds addressable range");
    }
    result.chan_axis = ChanAxisTable(nb * nc);
    for (Index b = 0; b < nb; ++b) {
        const Index source = single_block ? tone_block.value_or(0) : b;
        // numSweeps can reserve future header slots before they are populated.
        // Only acquired blocks participate in the axis and its validation.
        if (!tones.row(source).allFinite())
            throw Error(ErrorCode::frequency, "nonfinite tone frequency in acquired block");
        if (!((mask.row(source).array() == 0) || (mask.row(source).array() == 1)).all())
            throw Error(ErrorCode::input, "tone mask must contain boolean values in acquired block");
        result.block_table.chan_start(b) = b * nc;
        result.block_table.chan_end(b) = (b + 1) * nc;
        auto &axis = result.chan_axis;
        axis.block.segment(b * nc, nc).setConstant(b);
        axis.chan.segment(b * nc, nc) = Eigen::Map<const IndexColumn>(info().channels.data(), nc);
        axis.f_tone.segment(b * nc, nc) = tones.row(source).transpose();
        axis.f_chan.segment(b * nc, nc) = axis.f_tone.segment(b * nc, nc) + info().lo_center_hz;
        axis.tone_amp.segment(b * nc, nc) = amp.row(source).transpose();
        axis.tone_phase.segment(b * nc, nc) = phase.row(source).transpose();
        axis.tone_mask.segment(b * nc, nc) = mask.row(source).transpose().array() != 0;
    }
    return result;
}
AcquisitionStatus ToltecAcquisition::status(const BlockIndex &index, CompletionEvidence evidence) const {
    if (index.source_token != impl_->source_token || index.samples != SampleRange{0, info().samples})
        throw Error(ErrorCode::selection, "completion index belongs to another acquisition or an earlier refresh");
    validate_index(index);
    auto steps = info().sweep_steps, repeats = info().samples_per_step;
    if (info().obs_type < 2 && (index.block_table.data_kind.unaryExpr([](Index kind) { return (kind & 7) != 0; })).any()) {
        // An observed sweep can occur in a timestream-labelled mixed file.
        // Pure timestreams must not interpret unused sweep-count headers.
        steps = impl_->sweep_count("Header.Toltec.NumSweepSteps");
        repeats = impl_->sweep_count("Header.Toltec.NumSamplesPerSweepStep");
    }
    std::vector<SweepExpectation> expected;
    if (steps && repeats)
        for (Index b = 0; b < index.block_table.size(); ++b)
            if (index.block_table.data_kind(b) & 7)
                expected.push_back({b, *steps, *repeats});
    auto result = inspect_acquisition(index, evidence, expected);
    if (const auto packets = packet_counts()) result.packet_check = inspect_packets(index, *packets);
    return result;
}
ModelParamsTable ToltecAcquisition::model_params_table(std::optional<Eigen::Index> block) const {
    auto &f = impl_->file;
    int v = f.var("Header.Toltec.ModelParams"), h = f.var("Header.Toltec.ModelParamsHeader");
    auto shape = f.shape(v), hs = f.shape(h);
    if (shape.size() != 3 || hs.size() != 2 || hs[0] != shape[1] ||
        shape[2] != info().channels.size() || !hs[1]) {
        throw Error(ErrorCode::shape, "invalid header model_params layout");
    }
    if (!block && shape[0] != 1) {
        throw Error(ErrorCode::model_params,
                    "multiple header model blocks: specify a model_params block");
    }
    auto b = block.value_or(0);
    if (b < 0 || static_cast<std::size_t>(b) >= shape[0]) {
        throw Error(ErrorCode::selection, "model_params block is out of range");
    }
    std::vector<char> names(detail::elements(hs));
    check(nc_get_var_text(f.id, h, names.data()));
    std::unordered_map<std::string, std::size_t> columns;
    for (std::size_t p = 0; p < hs[0]; ++p) {
        auto first = names.begin() + p * hs[1], last = first + hs[1];
        std::string name(first, std::find(first, last, '\0'));
        while (!name.empty() && name.back() == ' ') {
            name.pop_back();
        }
        if (name.empty() || !columns.emplace(name, p).second) {
            throw Error(ErrorCode::model_params, "empty or duplicate model parameter name");
        }
    }
    Matrix values(shape[1], shape[2]);
    const std::size_t start[]{static_cast<std::size_t>(b), 0, 0}, count[]{1, shape[1], shape[2]};
    check(nc_get_vara_double(f.id, v, start, count, values.data()));
    f.decode(v, {values.data(), static_cast<std::size_t>(values.size())});
    auto row = [&](std::string_view name) {
        auto it = columns.find(std::string(name));
        if (it == columns.end()) {
            throw Error(ErrorCode::model_params, "missing model parameter: " + std::string(name));
        }
        return values.row(it->second);
    };
    ModelParamsTable cal;
    cal.model = S21WithGainLinTrend::schema(); // legacy header profile
    cal.channels = info().channels;
    if (auto schema = f.text_attribute(v, ("model_schema_" + std::to_string(b)).c_str()); schema && !schema->empty())
        cal.model = detail::read_model_schema(YAML::Load(*schema));
    // Files predating explicit schemas use the v1 gainlintrend profile.
    cal.parameters.resize(shape[2], cal.model.parameters.size());
    cal.f_in_hz = row("f_in").transpose();
    if (columns.contains("f_out")) cal.f_out_hz = row("f_out").transpose();
    if (columns.contains("flag")) {
        cal.fit_flags.reserve(shape[2]);
        for (Index c = 0; c < static_cast<Index>(shape[2]); ++c)
            cal.fit_flags.push_back(fit_flag(row("flag")(c)));
    }
    for (std::size_t p = 0; p < cal.model.parameters.size(); ++p) {
        cal.parameters.col(p) = row(cal.model.parameters[p].name).transpose();
    }
    cal.source = info().source + "#Header.Toltec.ModelParams[" + std::to_string(b) + "]";
    if (f.maybe_var("Header.Toltec.ModelParamsAccumLen")) {
        cal.accumlen = f.scalar("Header.Toltec.ModelParamsAccumLen");
    }
    return cal;
}

ModelParamsTable read_model_params_ecsv(const std::filesystem::path &path,
                                  std::span<const Index> positional) {
    std::ifstream input(path);
    if (!input) {
        throw Error(ErrorCode::input, "cannot open model_params: " + path.string());
    }
    auto header = tula::ecsv::ECSVHeader::read(input);
    if (header.delimiter() != ' ' && header.delimiter() != ',') {
        throw Error(ErrorCode::input, "ECSV delimiter must be space or comma");
    }
    std::unordered_map<std::string, std::size_t> columns;
    for (std::size_t c = 0; c < header.size(); ++c) {
        if (!columns.emplace(header.cols()[c].name, c).second) {
            throw Error(ErrorCode::model_params, "duplicate ECSV column name");
        }
    }
    auto column = [&](std::string_view name) {
        auto it = columns.find(std::string(name));
        if (it == columns.end()) {
            throw Error(ErrorCode::model_params, "missing ECSV column: " + std::string(name));
        }
        const auto &col = header.cols()[it->second];
        if (col.subtype || (col.datatype != "float64" && col.datatype != "float32" &&
                            col.datatype != "int64" && col.datatype != "int32")) {
            throw Error(ErrorCode::model_params,
                        "model_params columns must be scalar numeric values: " + std::string(name));
        }
        return it->second;
    };
    ModelParamsTable cal;
    cal.model = S21WithGainLinTrend::schema(); // unversioned legacy ECSV profile
    const auto meta = detail::ecsv_metadata(header.meta());
    if (meta["schema"] && meta["schema"].as<std::string>() != "kids.fit/1")
        throw Error(ErrorCode::model_params, "unsupported fit report schema");
    const bool explicit_schema = static_cast<bool>(meta["model_schema"]);
    if (explicit_schema) cal.model = detail::read_model_schema(meta["model_schema"]);
    if (meta["model"] && meta["model"].as<std::string>() != cal.model.name)
        throw Error(ErrorCode::model_params, "model identity disagrees with model_schema");
    if (meta["schema"] && !explicit_schema)
        throw Error(ErrorCode::model_params, "versioned fit reports require model_schema");
    std::vector<std::size_t> fields{column("f_in")};
    std::vector<double> factors{detail::hz_factor(header.cols()[fields[0]].unit.value_or(""))};
    const auto known = S21WithGainLinTrend::schema();
    for (auto &parameter : cal.model.parameters) {
        const auto field = column(parameter.name);
        const auto unit = header.cols()[field].unit.value_or("");
        if (explicit_schema && unit != parameter.unit)
            throw Error(ErrorCode::model_params, "column unit disagrees with model_schema: " + parameter.name);
        double factor = 1;
        if (cal.model.name == known.name && cal.model.version == known.version) {
            const auto it = std::find_if(known.parameters.begin(), known.parameters.end(),
                                        [&](const auto &p) { return p.name == parameter.name; });
            if (it != known.parameters.end() && it->unit == "Hz") {
                factor = detail::hz_factor(unit);
                parameter.unit = "Hz";
            } else if (!unit.empty() && unit != "1") {
                throw Error(ErrorCode::model_params, "unsupported model coefficient unit: " + unit);
            } else parameter.unit = "";
        }
        fields.push_back(field);
        factors.push_back(factor);
    }
    std::optional<std::size_t> id;
    if (columns.contains("chan") && columns.contains("channel_id")) {
        throw Error(ErrorCode::selection, "ambiguous ECSV: both chan and channel_id are present");
    }
    if (columns.contains("chan") || columns.contains("channel_id")) {
        if (!positional.empty()) {
            throw Error(ErrorCode::selection,
                        "cannot combine chan/channel_id and positional ECSV alignment");
        }
        id = column(columns.contains("chan") ? "chan" : "channel_id");
        if (header.cols()[*id].datatype != "int64" && header.cols()[*id].datatype != "int32") {
            throw Error(ErrorCode::selection, "chan/channel_id must have an integer ECSV datatype");
        }
    } else if (positional.empty()) {
        throw Error(ErrorCode::selection, "ECSV requires chan (or legacy channel_id) or explicit "
                                          "positional alignment");
    }
    const auto flag_column = columns.contains("flag") ? std::optional{column("flag")} : std::nullopt;
    const auto f_out_column = columns.contains("f_out") ? std::optional{column("f_out")} : std::nullopt;
    const auto f_out_factor = f_out_column
                                  ? detail::hz_factor(header.cols()[*f_out_column].unit.value_or(""))
                                  : 1.0;
    std::vector<double> f_out;
    std::vector<std::vector<double>> values;
    auto parser = aria::csv::CsvParser(input).delimiter(header.delimiter());
    for (auto &row : parser) {
        if (row.size() != header.size()) {
            throw Error(ErrorCode::shape, "ECSV row width does not match header");
        }
        if (id) {
            Index value;
            const auto &text = row[*id];
            auto result = std::from_chars(text.data(), text.data() + text.size(), value);
            if (result.ec != std::errc{} || result.ptr != text.data() + text.size()) {
                throw Error(ErrorCode::selection, "invalid ECSV channel identity");
            }
            cal.channels.push_back(value);
        }
        auto number = [&](std::size_t column) {
            const auto &text = row[column];
            std::size_t used = 0;
            double value;
            try {
                value = std::stod(text, &used);
            } catch (const std::exception &) {
                throw Error(ErrorCode::model_params, "invalid numeric ECSV model_params cell");
            }
            if (used != text.size()) {
                throw Error(ErrorCode::model_params, "invalid numeric ECSV model_params cell");
            }
            return value; // NaN/Inf are failed fits, not malformed table rows.
        };
        std::vector<double> data(fields.size());
        for (std::size_t n = 0; n < fields.size(); ++n) {
            data[n] = number(fields[n]) * factors[n];
        }
        if (flag_column) cal.fit_flags.push_back(fit_flag(number(*flag_column)));
        if (f_out_column) f_out.push_back(number(*f_out_column) * f_out_factor);
        values.push_back(data);
    }
    if (!id) {
        if (values.size() != positional.size()) {
            throw Error(ErrorCode::shape,
                        "positional ECSV row count does not match input channels");
        }
        cal.channels.assign(positional.begin(), positional.end());
    }
    (void)select_channels(cal.channels);
    cal.f_in_hz.resize(values.size());
    cal.parameters.resize(values.size(), cal.model.parameters.size());
    if (f_out_column) cal.f_out_hz = Eigen::Map<const Eigen::VectorXd>(f_out.data(), f_out.size());
    for (std::size_t c = 0; c < values.size(); ++c) {
        cal.f_in_hz(c) = values[c][0];
        for (std::size_t p = 0; p < cal.model.parameters.size(); ++p) {
            cal.parameters(c, p) = values[c][p + 1];
        }
    }
    auto metadata = [&](const YAML::Node &map) {
        if (!map.IsMap()) {
            throw Error(ErrorCode::input, "ECSV metadata must be a map or ordered map");
        }
        for (const auto &entry : map) {
            auto key = entry.first.as<std::string>();
            if (key == "__serialized_columns__") {
                throw Error(ErrorCode::model_params, "serialized or masked ECSV columns are not "
                                                    "supported by the scalar model_params profile");
            }
            if (key == "accumlen" || key == "Header.Toltec.AccumLen") {
                auto value = entry.second.as<double>();
                if (cal.accumlen && *cal.accumlen != value) {
                    throw Error(ErrorCode::normalization, "conflicting ECSV accumulation lengths");
                }
                cal.accumlen = value;
            }
        }
    };
    if (header.meta().IsMap()) {
        metadata(header.meta());
    } else if (header.meta().IsSequence()) {
        for (const auto &item : header.meta()) {
            metadata(item);
        }
    } else if (!header.meta().IsNull()) {
        throw Error(ErrorCode::input, "unsupported ECSV metadata");
    }
    cal.source = std::filesystem::absolute(path).string();
    return cal;
}
} // namespace kids::io
