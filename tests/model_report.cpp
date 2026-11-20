// Exercise the production ECSV/header readers and full joint solving.
#include <kids/io/toltec.h>
#include <kids/model/joint.h>
#include <kids/model/flags.h>
#include <yaml-cpp/yaml.h>
#include <fstream>
#include <iostream>
using namespace kids::reduce;
Matrix matrix(const YAML::Node &n) {
  Matrix result(n.size(),n[0].size());
  for (std::size_t i=0;i<n.size();++i) for (std::size_t j=0;j<n[i].size();++j) result(i,j)=n[i][j].as<double>();
  return result;
}
YAML::Node node(const Matrix &x) {
  YAML::Node result(YAML::NodeType::Sequence);
  for (Index i=0;i<x.rows();++i) {YAML::Node row; for (Index j=0;j<x.cols();++j) row.push_back(x(i,j)); result.push_back(row);}
  return result;
}
int main(int argc,char **argv) {
  if (argc!=3) return 2;
  try {
    auto input=YAML::LoadFile(argv[1]);
    YAML::Node output;
    for (auto [name,value]:fit_flag_definitions) output["flag_definitions"][std::string(name)]=value;
    for (auto mode:{"ecsv","stub"}) {
      auto cal=std::string(mode)=="ecsv"
        ? kids::io::read_model_params_ecsv(input[mode].as<std::string>())
        : kids::io::read_model_params_header(input[mode].as<std::string>(),input["block"].as<int>());
      if (cal.joint_models.size()!=1) throw std::runtime_error("expected one joint group");
      const auto &group=cal.joint_models[0];
      JointTimeStreamSolver solver(group.model);
      auto solved=solver.solve(matrix(input["I"]),matrix(input["Q"]),input["normalization"].as<double>());
      auto routed=solve_timestream(matrix(input["I"]),matrix(input["Q"]),TimeStreamSolver(cal,group.channels),input["normalization"].as<double>());
      if (routed.joint.size()!=1) throw std::runtime_error("expected routed joint result");
      output[mode]["routed_r"]=node(routed.joint[0].r);
      output[mode]["routed_fr"]=node(routed.joint[0].fr);
      output[mode]["routed_x"]=node(routed.joint[0].x);
      output[mode]["independent_masked"]=bool(routed.r.array().isNaN().all());
      for (Index i=0;i<routed.joint[0].flags.size();++i) output[mode]["routed_flags"].push_back(int(routed.joint[0].flags(i)));
      output[mode]["fr"]=node(solved.fr); output[mode]["r"]=node(solved.r);
      output[mode]["residual"]=node(solved.residual_norm);
      output[mode]["jacobian"]=node(solver.response_jacobian());
      output[mode]["accumlen"]=cal.accumlen.value_or(-1);
      output[mode]["model_report"]=YAML::Load(group.report_model);
      for (Index i=0;i<solved.flags.size();++i) output[mode]["flags"].push_back(int(solved.flags(i)));
      auto states=matrix(input["states"]); Matrix response(states.rows(),2*group.channels.size());
      for (Index i=0;i<states.rows();++i) {Eigen::VectorXd y; Matrix jac;solver.response(states.row(i).transpose(),y,jac);response.row(i)=y.transpose();}
      output[mode]["response"]=node(response);
    }
    YAML::Emitter text; text.SetDoublePrecision(17);text<<output;
    std::ofstream(argv[2])<<text.c_str();
  } catch (const std::exception &e) {std::cerr<<e.what()<<'\n';return 1;}
}
