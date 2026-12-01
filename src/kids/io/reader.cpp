#include "netcdf_detail.h"
#include "model_schema_detail.h"
#include "joint_schema_detail.h"
#include <charconv>
#include <atomic>
#include <csv_parser/parser.hpp>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <numbers>
#include <tula/ecsv/hdr.h>
#include <unordered_map>
#include <set>
#include <tula/filename.h>

namespace kids::io {
using namespace reduce;
using detail::check;
static ModelParamsTable read_model_report(std::istream &, const std::string &, std::span<const Index>);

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

namespace {
const std::set<std::string> model_variables{
    "Header.Toltec.ModelParams", "Header.Toltec.ModelParamsHeader"};

std::set<std::string> stub_names(const detail::NcFile &file, const char *attribute) {
    auto text = file.text_attribute(NC_GLOBAL, attribute);
    if (!text) throw Error(ErrorCode::input, std::string("missing stub manifest: ") + attribute);
    auto node = YAML::Load(*text);
    if (!node.IsSequence() || node.size() == 0)
        throw Error(ErrorCode::input, "stub manifest must be a nonempty list of variable names");
    std::set<std::string> names;
    for (const auto &entry : node) {
        const auto name = entry.as<std::string>();
        if (!names.insert(name).second || !file.maybe_var(name.c_str()))
            throw Error(ErrorCode::input, "duplicate or missing stub variable: " + name);
    }
    return names;
}

void match_variable(const detail::NcFile &raw, const detail::NcFile &stub,
                    const std::string &name) {
    const auto a = raw.var(name.c_str()), b = stub.var(name.c_str());
    if (raw.shape(a) != stub.shape(b) || raw.units(a) != stub.units(b))
        throw Error(ErrorCode::input, "stub target shape/units differ: " + name);
    nc_type ta, tb;
    check(nc_inq_vartype(raw.id, a, &ta));
    check(nc_inq_vartype(stub.id, b, &tb));
    const auto n = detail::elements(raw.shape(a));
    if (ta == NC_CHAR && tb == NC_CHAR) {
        std::vector<char> left(n), right(n);
        check(nc_get_var_text(raw.id, a, left.data()));
        check(nc_get_var_text(stub.id, b, right.data()));
        if (left == right) return;
    } else if (ta != NC_CHAR && tb != NC_CHAR && ta != NC_STRING && tb != NC_STRING) {
        std::vector<double> left(n), right(n);
        raw.read(a, left); stub.read(b, right);
        if (std::equal(left.begin(), left.end(), right.begin(),
                       [](double x, double y) { return x == y || (std::isnan(x) && std::isnan(y)); })) return;
    }
    throw Error(ErrorCode::input, "stub target differs from acquisition: " + name);
}

std::filesystem::path select_model_source(const std::filesystem::path &source,
                                          const std::vector<AcquisitionStub> &stubs) {
    if (stubs.empty()) return source;
    detail::NcFile raw(source);
    for (const auto &application : stubs) {
        detail::NcFile stub(application.filepath);
        const auto fields = stub_names(stub, "tolteca_stub_fields");
        const auto matches = stub_names(stub, "tolteca_stub_match");
        if (fields != model_variables)
            throw Error(ErrorCode::input, "native KIDs stubs must supply exactly the complete model group");
        for (const auto *name : {"Master", "ObsNum", "SubObsNum", "ScanNum", "RoachIndex",
                                "TargSweepObsNum", "TargSweepSubObsNum", "TargSweepScanNum",
                                "AccumLen", "LoCenterFreq", "DriveAtten", "SenseAtten",
                                "ToneFreq", "ToneAmp", "TonePhase", "ToneMask"}) {
            if (!matches.contains(std::string("Header.Toltec.") + name))
                throw Error(ErrorCode::input, std::string("model stub must match target header: ") + name);
        }
        for (const auto &name : matches) {
            if (fields.contains(name) || !name.starts_with("Header.Toltec."))
                throw Error(ErrorCode::input, "invalid model stub target match variable: " + name);
            match_variable(raw, stub, name);
        }
    }
    const auto variables = acquisition_variable_sources(source, stubs);
    const auto selected = variables.find("Header.Toltec.ModelParams");
    return selected == variables.end() ? source : selected->second;
}
} // namespace

std::map<std::string, std::filesystem::path> acquisition_variable_sources(
    const std::filesystem::path &source, const std::vector<AcquisitionStub> &stubs,
    const std::vector<std::string> &required_matches) {
    detail::NcFile raw(source);
    std::map<std::string, std::filesystem::path> selected;
    std::map<std::string, std::size_t> dimensions;
    int ndims;
    check(nc_inq_ndims(raw.id, &ndims));
    for (int d = 0; d < ndims; ++d) {
        char name[NC_MAX_NAME + 1]; std::size_t size;
        check(nc_inq_dim(raw.id, d, name, &size));
        dimensions[name] = size;
    }
    const std::set<std::string> coordinates{
        "Data.TelescopeBackend.SourceRaAct", "Data.TelescopeBackend.SourceDecAct",
        "Data.TelescopeBackend.ActParAng"};
    auto present = [&](const std::string &name) {
        return selected.contains(name) || raw.maybe_var(name.c_str()).has_value();
    };
    for (const auto &application : stubs) {
        detail::NcFile stub(application.filepath);
        const auto fields = stub_names(stub, "tolteca_stub_fields");
        const auto matches = stub_names(stub, "tolteca_stub_match");
        for (const auto &name : required_matches)
            if (!matches.contains(name))
                throw Error(ErrorCode::input, "stub must match target variable: " + name);
        for (const auto &name : matches) {
            if (fields.contains(name))
                throw Error(ErrorCode::input, "stub payload overlaps target match: " + name);
            match_variable(raw, stub, name);
        }
        auto remaining = fields;
        auto group = [&](const std::set<std::string> &names, bool legacy_model) {
            if (std::none_of(names.begin(), names.end(), [&](const auto &n) { return fields.contains(n); })) return;
            if (!std::includes(fields.begin(), fields.end(), names.begin(), names.end()))
                throw Error(ErrorCode::input, "stub must supply the complete coupled field group");
            if (application.mode != StubMode::default_ ||
                std::none_of(names.begin(), names.end(), present)) return;
            const bool complete = legacy_model
                ? present("Header.Toltec.ModelParams") && present("Header.Toltec.ModelParamsHeader")
                : std::all_of(names.begin(), names.end(), present);
            if (!complete) throw Error(ErrorCode::input, "cannot default a partially present coupled field group");
            for (const auto &name : names) remaining.erase(name);
        };
        group(model_variables, true);
        group(coordinates, false);
        for (const auto &name : remaining) {
            if (application.mode == StubMode::default_ && present(name)) continue;
            const auto v = stub.var(name.c_str());
            const auto shape = stub.shape(v);
            std::vector<int> dims(shape.size());
            check(nc_inq_vardimid(stub.id, v, dims.data()));
            for (std::size_t d = 0; d < dims.size(); ++d) {
                char dim_name[NC_MAX_NAME + 1];
                check(nc_inq_dimname(stub.id, dims[d], dim_name));
                const auto existing = dimensions.find(dim_name);
                const bool model_dimension = model_variables.contains(name) &&
                    (std::string_view(dim_name) == "modelParamsNum" ||
                     std::string_view(dim_name) == "modelParamsHeaderLen");
                if (!model_dimension && existing != dimensions.end() && existing->second != shape[d])
                    throw Error(ErrorCode::shape, "stub dimension differs from acquisition: " + std::string(dim_name));
                dimensions[dim_name] = shape[d];
            }
            selected[name] = application.filepath;
        }
    }
    return selected;
}

std::vector<AcquisitionStub> resolve_stubs(const YAML::Node &entries,
                                         const std::filesystem::path &input,
                                         const std::filesystem::path &base) {
    std::vector<AcquisitionStub> result;
    if (!entries || entries.IsNull()) return result;
    if (!entries.IsSequence()) throw Error(ErrorCode::input, "stubs must be an ordered list");
    for (const auto &entry : entries) {
        if (!entry.IsMap()) throw Error(ErrorCode::input, "stub entries must be mappings");
        std::set<std::string> keys;
        for (const auto &pair : entry) {
            const auto key = pair.first.as<std::string>();
            if (!keys.insert(key).second || (key != "filepath" && key != "path" && key != "name" && key != "mode"))
                throw Error(ErrorCode::input, "unknown or duplicate stub key: " + key);
        }
        const auto mode = entry["mode"].as<std::string>();
        if (mode != "override" && mode != "default") throw Error(ErrorCode::input, "stub mode must be override or default");
        std::filesystem::path path;
        if (entry["filepath"] && !entry["path"] && !entry["name"]) {
            const auto value = entry["filepath"].as<std::string>();
            if (value.empty()) throw Error(ErrorCode::input, "empty stub filepath");
            path = std::filesystem::absolute(base / value);
        } else if (!entry["filepath"] && entry["path"] && entry["name"]) {
            const auto directory = entry["path"].as<std::string>(), name = entry["name"].as<std::string>();
            if (directory.empty() || name.empty() || std::filesystem::path(name).is_absolute())
                throw Error(ErrorCode::input, "stub rules require a directory and relative name");
            path = tula::filename_utils::parse_pattern((base / directory / name).string(), input.string());
        } else {
            throw Error(ErrorCode::input, "stub requires filepath or both path and name");
        }
        result.push_back({path, mode == "override" ? StubMode::override : StubMode::default_});
    }
    return result;
}

struct ToltecAcquisition::Impl {
    detail::NcFile file;
    AcquisitionInfo info;
    std::vector<AcquisitionStub> stubs;
    std::filesystem::path model_source;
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
    explicit Impl(const std::filesystem::path &path,
                  const std::vector<AcquisitionStub> &applications = {})
        : file(path), stubs(applications), model_source(select_model_source(path, applications)) {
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
struct ToltecAcquisition::State {
    std::unique_ptr<Impl> impl;
    explicit State(const std::filesystem::path &path, const std::vector<AcquisitionStub> &stubs)
        : impl(std::make_unique<Impl>(path, stubs)) {}
};
ToltecAcquisition::ToltecAcquisition(const std::filesystem::path &path,
                                     const std::vector<AcquisitionStub> &stubs)
    : state_(std::make_shared<State>(path, stubs)) {}
ToltecAcquisition::ToltecAcquisition(std::shared_ptr<State> state) : state_(std::move(state)) {}
ToltecAcquisition::Impl &ToltecAcquisition::get() const {
    if (!is_open()) throw Error(ErrorCode::input, "ToltecAcquisition is closed");
    return *state_->impl;
}
bool ToltecAcquisition::is_open() const noexcept { return state_ && bool(state_->impl); }
void ToltecAcquisition::close() noexcept { if (state_) state_->impl.reset(); }
ToltecAcquisition::~ToltecAcquisition() = default;
ToltecAcquisition::ToltecAcquisition(ToltecAcquisition &&) noexcept = default;
ToltecAcquisition &ToltecAcquisition::operator=(ToltecAcquisition &&) noexcept = default;
const AcquisitionInfo &ToltecAcquisition::info() const { return get().info; }
void ToltecAcquisition::refresh() {
    state_->impl = std::make_unique<Impl>(std::filesystem::path(info().source), get().stubs);
}
BlockIndex ToltecAcquisition::identify_index(const AcquisitionOptions &options) const {
    if (!options.include_channel_axis && options.tone_block)
        throw Error(ErrorCode::selection, "tone block selection requires channel-axis projection");
    auto axes = options.include_channel_axis
                    ? index(options.indexing, options.explicit_blocks, options.tone_block)
                    : sample_index(options.indexing, options.explicit_blocks);
    axes.status = status(axes, options.completion);
    return axes;
}
namespace detail {
struct BlocksData {
    ToltecAcquisition source;
    AcquisitionInfo info;
    BlockIndex index;
    BlocksData(ToltecAcquisition source_, BlockIndex index_)
        : source(std::move(source_)), info(source.info()), index(std::move(index_)) {}
};
} // namespace detail
Blocks ToltecAcquisition::identify_blocks(const AcquisitionOptions &options) const {
    auto index = identify_index(options);
    return Blocks(std::make_shared<const detail::BlocksData>(ToltecAcquisition(state_), std::move(index)));
}
Blocks::Blocks(std::shared_ptr<const detail::BlocksData> data) : data_(std::move(data)) {}
const BlockIndex &Blocks::index() const { return data_->index; }
const AcquisitionStatus &Blocks::status() const { return index().status; }
const AcquisitionInfo &Blocks::info() const { return data_->info; }
Index Blocks::size() const { return index().block_table.size(); }
Block Blocks::at(Index position) const {
    if (position < -size() || position >= size())
        throw Error(ErrorCode::selection, "block position is out of range");
    return Block(data_, position < 0 ? position + size() : position);
}
Block Blocks::last() const { return at(-1); }
std::optional<Block> Blocks::last_complete() const {
    if (auto id = status().last_complete_block) return at(*id);
    return std::nullopt;
}
std::optional<Block> Blocks::ongoing() const {
    if (auto id = status().ongoing_block) return at(*id);
    return std::nullopt;
}
BlockData Blocks::read(Index block, std::span<const Index> channels,
                       std::optional<SampleRange> samples) const {
    return at(block).read(channels, samples);
}
BlockData Blocks::read_blocks(std::span<const Index> blocks, std::span<const Index> channels,
                              std::optional<SampleRange> samples) const {
    return data_->source.read_blocks(index(), blocks, channels, samples);
}
Block::Block(std::shared_ptr<const detail::BlocksData> data, Index id)
    : data_(std::move(data)), id_(id) {}
const BlockIndex &Block::index() const { return data_->index; }
const AcquisitionInfo &Block::info() const { return data_->info; }
SampleRange Block::samples() const { return index().block_table[id_].samples; }
Index Block::data_kind() const { return index().block_table.data_kind(id_); }
const BlockStatus &Block::status() const { return index().status.blocks.at(id_); }
BlockData Block::read(std::span<const Index> channels, std::optional<SampleRange> samples) const {
    return data_->source.read_block(index(), id_, channels, samples);
}
ModelParamsTable Block::model_params(std::optional<Index> header_slot) const {
    return data_->source.model_params_table(index(), id_, header_slot);
}
ModelParamsTable Block::bind_model_params(ModelParamsTable table) const {
    if (index().source_token != data_->source.get().source_token)
        throw Error(ErrorCode::selection, "block belongs to an earlier acquisition refresh");
    return reduce::bind_model_params(std::move(table), index(), id_);
}

SampleChunk ToltecAcquisition::read(SampleRange range, std::span<const Index> channels) const {
    if (range.begin < 0 || range.end < range.begin || range.end > info().samples)
        throw Error(ErrorCode::selection, "sample range is outside the acquisition extent");
    const auto &f = get().file;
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
    result.i = select(get().i);
    result.q = select(get().q);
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
    if (index.source_token != get().source_token || index.samples != SampleRange{0, info().samples})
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
    auto &f = get().file;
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
    auto &f = get().file;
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
    auto &f = get().file;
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
    auto &f = get().file;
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
    result.source_token = get().source_token;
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
    auto &f = get().file;
    auto result = sample_index(options, explicit_blocks);
    auto tones = tone_hz();
    const Index nb = result.block_table.size(), nc = info().channels.size();
    if ((!tone_block && tones.rows() < nb) || (tone_block && nb != 1) ||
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
        const Index source = tone_block.value_or(b);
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
    if (index.source_token != get().source_token || index.samples != SampleRange{0, info().samples})
        throw Error(ErrorCode::selection, "completion index belongs to another acquisition or an earlier refresh");
    validate_index(index);
    auto steps = info().sweep_steps, repeats = info().samples_per_step;
    if (info().obs_type < 2 && (index.block_table.data_kind.unaryExpr([](Index kind) { return (kind & 7) != 0; })).any()) {
        // An observed sweep can occur in a timestream-labelled mixed file.
        // Pure timestreams must not interpret unused sweep-count headers.
        steps = get().sweep_count("Header.Toltec.NumSweepSteps");
        repeats = get().sweep_count("Header.Toltec.NumSamplesPerSweepStep");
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
ModelParamsTable ToltecAcquisition::model_params_table(const BlockIndex &index, Index block,
                                                       std::optional<Index> header_slot) const {
    if (index.source_token != get().source_token || index.samples != SampleRange{0, info().samples})
        throw Error(ErrorCode::selection, "model index belongs to another acquisition or an earlier refresh");
    (void)select_blocks(index, std::span<const Index>(&block, 1));
    return bind_model_params(read_model_params_header(header_slot.value_or(block)), index, block);
}
namespace {
ModelParamsTable read_header_model(const detail::NcFile &f, const std::string &source,
                                  Index b, std::span<const Index> channels) {
    int v = f.var("Header.Toltec.ModelParams"), h = f.var("Header.Toltec.ModelParamsHeader");
    auto shape = f.shape(v), hs = f.shape(h);
    if (shape.size() != 3 || hs.size() != 2 || hs[0] != shape[1] ||
        shape[2] != channels.size() || !hs[1]) {
        throw Error(ErrorCode::shape, "invalid header model_params layout");
    }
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
    if (auto encoded=f.text_attribute(v,("ecsv_header_"+std::to_string(b)).c_str()); encoded && !encoded->empty()) {
        std::istringstream descriptor(*encoded);
        auto header=tula::ecsv::ECSVHeader::read(descriptor);
        std::ostringstream text;
        text << *encoded;
        if (encoded->back()!='\n') text << '\n';
        text << std::setprecision(17);
        for (std::size_t c=0;c<shape[2];++c) {
            for (std::size_t p=0;p<header.size();++p) {
                const auto &name=header.cols()[p].name;
                if (!columns.contains(name)) throw Error(ErrorCode::model_params,"ECSV header column is absent from model values");
                const auto value=values(columns.at(name),c);
                const auto &type=header.cols()[p].datatype;
                if (type.starts_with("int") || type.starts_with("uint")) {
                    const bool sign=type.starts_with("int");
                    const auto bits=std::stoi(type.substr(sign?3:4));
                    if (!std::isfinite(value) || std::trunc(value)!=value || std::abs(value)>9007199254740992. ||
                        value<(sign?-std::pow(2.,bits-1):0.) || value>=(sign?std::pow(2.,bits-1):std::pow(2.,bits)))
                        throw Error(ErrorCode::model_params,"unrepresentable integer model cell");
                } else if (type=="float32") {
                    if (std::isfinite(value) && std::abs(value)>std::numeric_limits<float>::max())
                        throw Error(ErrorCode::model_params,"unrepresentable float32 model cell");
                } else if (type!="float64") throw Error(ErrorCode::model_params,"model ECSV columns must be scalar numeric");
                if (p) text << header.delimiter();
                text << value;
            }
            text << '\n';
        }
        std::istringstream input(text.str());
        auto cal=read_model_report(input,source+"#Header.Toltec.ModelParams["+std::to_string(b)+"]",{});
        if (cal.channels != std::vector<Index>(channels.begin(),channels.end()))
            throw Error(ErrorCode::selection,"model report channel order differs from acquisition");
        return cal;
    }
    auto row = [&](std::string_view name) {
        auto it = columns.find(std::string(name));
        if (it == columns.end()) {
            throw Error(ErrorCode::model_params, "missing model parameter: " + std::string(name));
        }
        return values.row(it->second);
    };
    ModelParamsTable cal;
    cal.model = S21WithGainLinTrend::schema(); // legacy header profile
    cal.channels.assign(channels.begin(), channels.end());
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
    cal.source = source + "#Header.Toltec.ModelParams[" + std::to_string(b) + "]";
    return cal;
}
} // namespace

ModelParamsTable ToltecAcquisition::read_model_params_header(Index b) const {
    const auto &impl = get();
    if (impl.stubs.empty()) return read_header_model(impl.file, info().source, b, info().channels);
    detail::NcFile model(impl.model_source);
    return read_header_model(model, impl.model_source.string(), b, info().channels);
}

ModelParamsTable read_model_params_header(const std::filesystem::path &source, Index slot,
                                          const std::vector<AcquisitionStub> &stubs) {
    const auto selected = select_model_source(source, stubs);
    detail::NcFile model(selected);
    const auto shape = model.shape(model.var("Header.Toltec.ModelParams"));
    if (shape.size() != 3) throw Error(ErrorCode::shape, "invalid header model_params layout");
    std::vector<Index> channels(shape[2]);
    std::iota(channels.begin(), channels.end(), Index{0});
    return read_header_model(model, selected.string(), slot, channels);
}

ModelParamsTable read_model_params_ecsv(const std::filesystem::path &path,
                                  std::span<const Index> positional) {
    std::ifstream input(path);
    if (!input) throw Error(ErrorCode::input,"cannot open model_params: "+path.string());
    return read_model_report(input,std::filesystem::absolute(path).string(),positional);
}

static ModelParamsTable read_model_report(std::istream &input, const std::string &source,
                                         std::span<const Index> positional) {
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
        const std::set<std::string> numeric{"float64","float32","int8","int16","int32","int64","uint8","uint16","uint32","uint64"};
        if (col.subtype || !numeric.contains(col.datatype)) {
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
    if (meta["joint_models"]) cal.joint_models = detail::read_joint_models(meta["joint_models"]);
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
        if (!header.cols()[*id].datatype.starts_with("int") && !header.cols()[*id].datatype.starts_with("uint")) {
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
    cal.source = source;
    return cal;
}
} // namespace kids::io
