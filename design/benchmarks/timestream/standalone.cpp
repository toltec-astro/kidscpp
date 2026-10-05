// A small experiment executable, not the production Kidscpp CLI.
#include <netcdf.h>
#include <sys/resource.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

extern "C" int kidscpp_bench_solve(const double*, const double*, const double*,
    double, std::ptrdiff_t, std::ptrdiff_t, double*, double*) noexcept;
extern "C" const char* kidscpp_bench_eigen_version() noexcept;
using Clock = std::chrono::steady_clock;
double ms(Clock::time_point a, Clock::time_point b) {
    return std::chrono::duration<double, std::milli>(b-a).count();
}
void check(int status) {
    if (status != NC_NOERR) throw std::runtime_error(nc_strerror(status));
}
struct File {
    int id;
    explicit File(const char* path) { check(nc_open(path, NC_NOWRITE, &id)); }
    ~File() { nc_close(id); }
    int var(const char* name) const { int v; check(nc_inq_varid(id,name,&v)); return v; }
    std::vector<size_t> shape(int v) const {
        int rank; check(nc_inq_varndims(id,v,&rank));
        std::vector<int> dims(rank); check(nc_inq_vardimid(id,v,dims.data()));
        std::vector<size_t> result(rank);
        for (int k=0;k<rank;++k) check(nc_inq_dimlen(id,dims[k],&result[k]));
        return result;
    }
    double scalar(const char* name) const {
        int v=var(name);
        const auto s=shape(v);
        if (!std::all_of(s.begin(),s.end(),[](auto n){return n==1;}))
            throw std::runtime_error("expected scalar header");
        double value; check(nc_get_var_double(id,v,&value)); return value;
    }
};
struct Input {
    size_t samples, channels, available, flagged;
    double iq_norm, fsmp;
    std::vector<double> i,q;
    std::map<std::string,std::vector<double>> model;
};
Input read(const char* path, size_t count) {
    File f{path};
    auto shape=f.shape(f.var("Data.Toltec.Is"));
    if (shape.size()!=2 || shape!=f.shape(f.var("Data.Toltec.Qs")))
        throw std::runtime_error("I/Q dimensions must match (sample, channel)");
    const double kind=f.scalar("Header.Toltec.ObsType");
    if (kind>=2 && kind<=4) throw std::runtime_error("sweep input is not supported");
    Input d{};
    d.available=shape[0]; d.channels=shape[1]; d.samples=count ? count : d.available;
    if (!d.samples || d.samples>d.available || !d.channels)
        throw std::runtime_error("sample count is outside the file");
    d.iq_norm=f.scalar("Header.Toltec.AccumLen") / double(1<<19);
    if (f.scalar("Header.Toltec.ObsNum")<=10899 && f.scalar("Header.Toltec.Master")!=3)
        d.iq_norm=1.;
    d.fsmp=f.scalar("Header.Toltec.SampleFreq");
    const int h=f.var("Header.Toltec.ModelParamsHeader");
    const auto hs=f.shape(h);
    const int m=f.var("Header.Toltec.ModelParams");
    const auto s=f.shape(m);
    if (hs.size()!=2 || s!=std::vector<size_t>{1,hs[0],d.channels})
        throw std::runtime_error("benchmark requires one model block with matching channels");
    std::vector<char> names(hs[0]*hs[1]); check(nc_get_var_text(f.id,h,names.data()));
    std::vector<double> values(s[1]*s[2]); check(nc_get_var_double(f.id,m,values.data()));
    for (size_t j=0;j<hs[0];++j) {
        const auto first=names.begin()+j*hs[1], last=first+hs[1];
        std::string name(first,std::find(first,last,'\0'));
        while (!name.empty() && name.back()==' ') name.pop_back();
        if (!d.model.emplace(name, std::vector<double>(values.begin()+j*d.channels,
                values.begin()+(j+1)*d.channels)).second)
            throw std::runtime_error("duplicate model parameter name");
    }
    if (d.model.contains("flag"))
        d.flagged=std::count_if(d.model.at("flag").begin(),d.model.at("flag").end(),
                               [](double v){return v!=0;});
    const std::array<size_t,2> start{0,0}, extent{d.samples,d.channels};
    d.i.resize(d.samples*d.channels); d.q.resize(d.i.size());
    check(nc_get_vara_double(f.id,f.var("Data.Toltec.Is"),start.data(),extent.data(),d.i.data()));
    check(nc_get_vara_double(f.id,f.var("Data.Toltec.Qs"),start.data(),extent.data(),d.q.data()));
    return d;
}
std::vector<double> prepare(const Input& d) {
    constexpr std::array names{"f_in","fp","Qr","Qc","fr","A","normI","normQ",
                               "slopeI","slopeQ","interceptI","interceptQ"};
    for (const auto* name:names) {
        const auto& row=d.model.at(name);
        if (!std::all_of(row.begin(),row.end(),[](double v){return std::isfinite(v);}))
            throw std::runtime_error("nonfinite model parameters");
    }
    if (!std::isfinite(d.iq_norm) || d.iq_norm<=0)
        throw std::runtime_error("invalid accumulation normalization");
    std::vector<double> c(7*d.channels);
    for (size_t k=0;k<d.channels;++k) {
        auto p=[&](const char* name){return d.model.at(name)[k];};
        double gi=p("normI"),gq=p("normQ"),norm2=gi*gi+gq*gq;
        if (norm2<=0 || p("Qc")<=0 || p("Qr")<=0 || p("fr")<=0)
            throw std::runtime_error("invalid calibration: zero/nonpositive gain, Qc, Qr or fr");
        const double df=p("f_in")-p("fp");
        const std::array row{p("interceptI")+df*p("slopeI"),p("interceptQ")+df*p("slopeQ"),
                             gi,gq,norm2,p("Qc"),p("A")};
        for (size_t j=0;j<row.size();++j) c[j*d.channels+k]=row[j];
    }
    return c;
}
int main(int argc, char** argv) {
    const auto begin=Clock::now();
    try {
        if (argc<4) throw std::runtime_error("usage: eigen_bench FILE SAMPLES(0=all) REPEATS [OUTPUT_BINARY] [--pipeline-repeats N]");
        const auto count=std::stoull(argv[2]); const int repeats=std::stoi(argv[3]);
        if (repeats<1) throw std::runtime_error("repeats must be positive");
        std::string output; int pipeline_repeats=0;
        for (int arg=4;arg<argc;++arg) {
            if (std::string{argv[arg]}=="--pipeline-repeats" && arg+1<argc) {
                pipeline_repeats=std::stoi(argv[++arg]);
                if (pipeline_repeats<0) throw std::runtime_error("pipeline repeats must be nonnegative");
            } else if (output.empty()) output=argv[arg];
            else throw std::runtime_error("unexpected extra argument");
        }
        const auto read_begin=Clock::now(); auto d=read(argv[1],count);
        const auto read_end=Clock::now(); const auto c=prepare(d); const auto prep_end=Clock::now();
        std::vector<double> timings;
        double first_ready_ms=0., witness=0.;
        for (int j=0;j<repeats;++j) {
            const auto a=Clock::now();
            // new[] leaves double storage uninitialized, like numpy.empty.
            // vectors would value-initialize it and unfairly add a zero-fill pass.
            auto xx=std::make_unique_for_overwrite<double[]>(d.i.size());
            auto rr=std::make_unique_for_overwrite<double[]>(d.i.size());
            if (kidscpp_bench_solve(d.i.data(),d.q.data(),c.data(),d.iq_norm,d.samples,d.channels,
                                    xx.get(),rr.get())!=0)
                throw std::runtime_error("Eigen kernel failed");
            const auto b=Clock::now(); timings.push_back(ms(a,b));
            if (j==0) first_ready_ms=ms(begin,b);
            witness+=xx[(static_cast<size_t>(j)*997)%d.i.size()];
            if (j==repeats-1 && !output.empty()) {
                std::ofstream out(output,std::ios::binary);
                out.write(reinterpret_cast<const char*>(xx.get()),d.i.size()*sizeof(double));
                out.write(reinterpret_cast<const char*>(rr.get()),d.i.size()*sizeof(double));
                if (!out) throw std::runtime_error("output write failed");
            }
        }
        std::vector<double>().swap(d.i); std::vector<double>().swap(d.q); d.model.clear();
        std::vector<std::array<double,4>> pipeline;
        for (int j=0;j<pipeline_repeats;++j) {
            const auto t0=Clock::now(); auto input=read(argv[1],count);
            const auto t1=Clock::now(); const auto coeff=prepare(input);
            const auto t2=Clock::now();
            auto x=std::make_unique_for_overwrite<double[]>(input.i.size());
            auto r=std::make_unique_for_overwrite<double[]>(input.i.size());
            if (kidscpp_bench_solve(input.i.data(),input.q.data(),coeff.data(),input.iq_norm,
                                   input.samples,input.channels,x.get(),r.get())!=0)
                throw std::runtime_error("Eigen kernel failed");
            const auto t3=Clock::now();
            pipeline.push_back({ms(t0,t1),ms(t1,t2),ms(t2,t3),ms(t0,t3)});
            witness+=x[0];
        }
        if (!std::isfinite(witness)) throw std::runtime_error("nonfinite output witness");
        struct rusage usage{}; getrusage(RUSAGE_SELF,&usage);
        std::cout<<std::setprecision(17)<<"{\"backend\":\"standalone-eigen\",\"samples\":"<<d.samples
            <<",\"channels\":"<<d.channels<<",\"available_samples\":"<<d.available
            <<",\"flagged_channels\":"<<d.flagged<<",\"sample_rate_hz\":"<<d.fsmp
            <<",\"iq_norm\":"<<d.iq_norm<<",\"eigen_version_macros\":\""<<kidscpp_bench_eigen_version()
            <<"\",\"read_ms\":"<<ms(read_begin,read_end)<<",\"prepare_ms\":"<<ms(read_end,prep_end)
            <<",\"first_ready_ms\":"<<first_ready_ms<<",\"maxrss_native\":"<<usage.ru_maxrss
            <<",\"witness\":"<<witness<<",\"solve_ms\":[";
        for (size_t j=0;j<timings.size();++j) std::cout<<(j?",":"")<<timings[j];
        std::cout<<"],\"resident_pipeline\":[";
        for (size_t j=0;j<pipeline.size();++j) {
            const auto& p=pipeline[j];
            std::cout<<(j?",":"")<<"{\"read_ms\":"<<p[0]<<",\"prepare_ms\":"<<p[1]
                <<",\"solve_ms\":"<<p[2]<<",\"total_ms\":"<<p[3]<<"}";
        }
        std::cout<<"]}\n";
    } catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
}
