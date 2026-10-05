// Experiment: raw sweep -> mean I/Q, population stddev, and fit frequencies.
// Read-only input. No fitter, finder, PSD, or production metadata serialization.
#include <Eigen/Core>
#include <netcdf.h>
#include <sys/resource.h>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Clock = std::chrono::steady_clock;
using Matrix = Eigen::Matrix<double,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor>;
using Row = Eigen::Array<double,1,Eigen::Dynamic>;
double elapsed(Clock::time_point a, Clock::time_point b) {
    return std::chrono::duration<double,std::milli>(b-a).count();
}
void check(int rc) { if (rc!=NC_NOERR) throw std::runtime_error(nc_strerror(rc)); }
struct File {
    int id;
    explicit File(const char* path) { check(nc_open(path,NC_NOWRITE,&id)); }
    ~File() { nc_close(id); }
    int var(const char* name) const { int v; check(nc_inq_varid(id,name,&v)); return v; }
    std::vector<size_t> shape(int v) const {
        int rank; check(nc_inq_varndims(id,v,&rank));
        std::vector<int> dims(rank); check(nc_inq_vardimid(id,v,dims.data()));
        std::vector<size_t> s(rank);
        for (int k=0;k<rank;++k) check(nc_inq_dimlen(id,dims[k],&s[k]));
        return s;
    }
    double scalar(const char* name) const {
        int v=var(name);
        if (!shape(v).empty()) throw std::runtime_error("expected scalar header");
        double x; check(nc_get_var_double(id,v,&x)); return x;
    }
    void read(const char* name,double* data) const {
        int v=var(name);
        for (auto attr:{"scale_factor","add_offset","_FillValue","missing_value"})
            if (nc_inq_att(id,v,attr,nullptr,nullptr)==NC_NOERR)
                throw std::runtime_error("benchmark does not support packed or masked variables");
        check(nc_get_var_double(id,v,data));
    }
};
struct Input { Matrix i,q,tone; std::vector<double> lo; double center; };
Input load(const char* path) {
    File f(path); Input d;
    const auto shape=f.shape(f.var("Data.Toltec.Is"));
    if (shape.size()!=2 || !shape[0] || !shape[1] || shape!=f.shape(f.var("Data.Toltec.Qs")) ||
        f.shape(f.var("Data.Toltec.LoFreq"))!=std::vector<size_t>{shape[0]})
        throw std::runtime_error("unsupported raw sweep layout");
    const auto kind=f.scalar("Header.Toltec.ObsType");
    if (kind!=2 && kind!=3 && kind!=4) throw std::runtime_error("not a sweep");
    auto tone_shape=f.shape(f.var("Header.Toltec.ToneFreq"));
    if (tone_shape.size()!=2 || tone_shape[1]!=shape[1])
        throw std::runtime_error("tone block/channel mismatch");
    d.center=f.scalar("Header.Toltec.LoCenterFreq");
    d.i.resize(shape[0],shape[1]); d.q.resize(shape[0],shape[1]);
    d.lo.resize(shape[0]); d.tone.resize(tone_shape[0],tone_shape[1]);
    f.read("Data.Toltec.Is",d.i.data()); f.read("Data.Toltec.Qs",d.q.data());
    f.read("Data.Toltec.LoFreq",d.lo.data()); f.read("Header.Toltec.ToneFreq",d.tone.data());
    if (!d.i.allFinite() || !d.q.allFinite() || !d.tone.allFinite() || !std::isfinite(d.center))
        throw std::runtime_error("nonfinite input");
    return d;
}
struct Group { size_t begin,end; double lo; };
using Blocks = std::vector<std::vector<Group>>;
Blocks group(const Input& d) {
    Blocks blocks(1);
    for (size_t begin=0;begin<d.lo.size();) {
        double lo=d.lo[begin];
        if (!std::isfinite(lo) || lo<=0) throw std::runtime_error("invalid LO frequency");
        if (begin && lo<d.lo[begin-1]) blocks.emplace_back();
        size_t end=begin+1;
        while (end<d.lo.size() && d.lo[end]==lo) ++end;
        blocks.back().push_back({begin,end,lo}); begin=end;
    }
    if (blocks.size()!=static_cast<size_t>(d.tone.rows()))
        throw std::runtime_error("LO-reset count differs from tone blocks");
    for (const auto& b:blocks)
        if (b.size()!=blocks[0].size()) throw std::runtime_error("benchmark requires equal step counts across blocks");
    return blocks;
}
struct Output {
    size_t blocks,channels,steps;
    std::array<std::vector<double>,5> fields;
    std::vector<double> counts,lo;
};
Output reduce(const Input& d,const Blocks& blocks) {
    Output out{blocks.size(),static_cast<size_t>(d.i.cols()),blocks[0].size(),{},{},{}};
    const size_t size=out.blocks*out.channels*out.steps;
    for (auto& field:out.fields) field.resize(size);
    out.counts.resize(out.blocks*out.steps); out.lo.resize(out.counts.size());
    Row mi(d.i.cols()),mq(d.i.cols()),vi(d.i.cols()),vq(d.i.cols());
    for (size_t b=0;b<out.blocks;++b) for (size_t s=0;s<out.steps;++s) {
        const auto g=blocks[b][s]; const double n=static_cast<double>(g.end-g.begin);
        mi.setZero(); mq.setZero(); vi.setZero(); vq.setZero();
        for (size_t t=g.begin;t<g.end;++t) {
            mi+=d.i.row(t).array(); mq+=d.q.row(t).array();
        }
        mi/=n; mq/=n;
        // Two-pass population variance: avoid E[x*x]-E[x]^2 cancellation.
        for (size_t t=g.begin;t<g.end;++t) {
            vi+=(d.i.row(t).array()-mi).square();
            vq+=(d.q.row(t).array()-mq).square();
        }
        vi=(vi/n).sqrt(); vq=(vq/n).sqrt();
        for (size_t c=0;c<out.channels;++c) {
            size_t k=(b*out.channels+c)*out.steps+s;
            out.fields[0][k]=mi(c); out.fields[1][k]=mq(c);
            out.fields[2][k]=vi(c); out.fields[3][k]=vq(c);
            out.fields[4][k]=(d.tone(b,c)+d.center)+(g.lo-d.center);
        }
        out.counts[b*out.steps+s]=n; out.lo[b*out.steps+s]=g.lo;
    }
    return out;
}
int main(int argc,char** argv) {
    try {
        if (argc<3 || argc>4) throw std::runtime_error("usage: native FILE REPEATS [OUTPUT_BINARY]");
        const int repeats=std::stoi(argv[2]);
        if (repeats<1) throw std::runtime_error("repeats must be positive");
        std::vector<std::array<double,4>> records;
        size_t channels=0,steps=0,blocks=0,samples=0;
        double witness=0.;
        for (int repeat=0;repeat<repeats;++repeat) {
            const auto t0=Clock::now(); auto d=load(argv[1]);
            const auto t1=Clock::now(); auto groups=group(d);
            const auto t2=Clock::now(); auto result=reduce(d,groups);
            const auto t3=Clock::now();
            records.push_back({elapsed(t0,t1),elapsed(t1,t2),elapsed(t2,t3),elapsed(t0,t3)});
            channels=result.channels;steps=result.steps;blocks=result.blocks;samples=d.i.rows();
            witness+=result.fields[0][repeat%result.fields[0].size()];
            if (argc==4 && repeat==repeats-1) {
                std::ofstream output(argv[3],std::ios::binary);
                auto write=[&](const auto& data) {
                    output.write(reinterpret_cast<const char*>(data.data()),data.size()*sizeof(double));
                };
                for (const auto& field:result.fields) write(field);
                write(result.counts);write(result.lo);
                if (!output) throw std::runtime_error("cannot write validation output");
            }
        }
        struct rusage usage{};getrusage(RUSAGE_SELF,&usage);
        std::cout<<std::setprecision(17)<<"{\"backend\":\"native\",\"shape\":["<<blocks<<','<<channels<<','<<steps
                 <<"],\"samples\":"<<samples<<",\"witness\":"<<witness
                 <<",\"maxrss_native\":"<<usage.ru_maxrss<<",\"runs\":[";
        for (size_t k=0;k<records.size();++k) {
            const auto& r=records[k];
            std::cout<<(k?",":"")<<"{\"load_ms\":"<<r[0]<<",\"group_ms\":"<<r[1]
                     <<",\"reduce_ms\":"<<r[2]<<",\"total_ms\":"<<r[3]<<'}';
        }
        std::cout<<"]}\n";
    } catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
