#include <gtest/gtest.h>
#include <kids/model/flags.h>
#include <kids/model/joint.h>
#include <kids/model/physical.h>
#include <numbers>

using namespace kids::reduce;
TEST(PhysicalSolver, AffineAndDelayRecoverFixedProbeState) {
  for (bool delay : {false, true}) {
    ModelParamsTable model;
    model.channels = {17};
    model.f_in_hz = Eigen::VectorXd::Constant(1, 501e6);
    model.model = delay ? KidsSweepWithDelayGain::schema()
                        : KidsSweepWithAffineGain::schema();
    model.parameters.resize(1, 9);
    model.parameters << 500e6, 501.01e6, 2e-5, 1e-5, 2e-6, 2., 1.,
        (delay ? 1e-8 : 2e-8), (delay ? 60e-9 : -1e-8);
    const double df = 1e6;
    const std::complex<double> h =
        delay ? std::complex<double>(2, 1) *
                    std::exp(std::complex<double>(1e-8, -2 * std::numbers::pi *
                                                            60e-9) *
                             df)
              : std::complex<double>(2, 1) +
                    std::complex<double>(2e-8, -1e-8) * df;
    Matrix i(3, 1), q(3, 1);
    for (int s = 0; s < 3; ++s) {
      const std::complex<double> w(1.5e-5 + s * 1e-6, -3e-5 + s * 1e-5);
      const auto z = h * (1. - std::complex<double>(1e-5, 2e-6) / w);
      i(s, 0) = 3 * z.real();
      q(s, 0) = 3 * z.imag();
    }
    auto prepared = TimeStreamSolver(model, model.channels);
    auto result = solve_timestream(i, q, prepared, 3);
    EXPECT_EQ(prepared.model_params().model, model.model);
    for (int s = 0; s < 3; ++s) {
      EXPECT_NEAR(result.r(s, 0), 1.5e-5 + s * 1e-6, 1e-18);
      EXPECT_NEAR(result.x(s, 0), -3e-5 + s * 1e-5, 1e-18);
      EXPECT_EQ(result.flags(s, 0), 0);
    }
    model.parameters(0, 3) = 0;
    auto bad = solve_timestream(i, q, TimeStreamSolver(model, model.channels));
    EXPECT_TRUE(std::isnan(bad.r(0, 0)));
    EXPECT_EQ(bad.flags(0, 0), invalid_model);
    model.model.parameters[0].unit = "MHz";
    EXPECT_THROW(TimeStreamSolver(model, model.channels), Error);
  }
}
JointModel pair_model() {
  JointModel m;
  m.probes.resize(2);
  m.fr.resize(2);
  m.r.resize(2);
  m.gain.resize(2);
  m.coupling.resize(2, 2);
  m.fr << 500e6, 500.03e6;
  m.probes = m.fr;
  m.r << 2e-5, 2.5e-5;
  m.gain << std::complex<double>(1, .5), std::complex<double>(.4, -1);
  m.coupling << std::complex<double>(1e-5, 2e-6),
      std::complex<double>(1.2e-5, -1e-6), std::complex<double>(1.1e-5, 1e-6),
      std::complex<double>(1.3e-5, -2e-6);
  m.iq_covariance = Matrix::Identity(4, 4) * 1e-8;
  return m;
}
TEST(JointSolver, RecoversBothStatesAndRejectsMissingInformation) {
  auto model = pair_model();
  model.coupling(0,1)=model.coupling(1,0)=0; // uniquely observable reference fixture
  JointTimeStreamSolver solver(model);
  EXPECT_EQ(solver.rank(), 4);
  EXPECT_LT(solver.condition(), 20);
  Matrix i(3, 2), q(3, 2);
  for (int s = 0; s < 3; ++s)
    for (int k = 0; k < 2; ++k) {
      std::complex<double> z = 1;
      for (int j = 0; j < 2; ++j) {
        const double r = model.r(j) * (1 + (j ? -.02 : .03) * s),
                     fr = model.fr(j) + (j ? -200 : 100) * s;
        z -= model.coupling(k, j) /
             std::complex<double>(r, model.probes(k) / fr - 1);
      }
      z *= model.gain(k);
      i(s, k) = z.real();
      q(s, k) = z.imag();
    }
  auto result = solver.solve(i, q);
  for (int s = 0; s < 3; ++s)
    for (int j = 0; j < 2; ++j) {
      EXPECT_EQ(result.flags(s), 0);
      EXPECT_NEAR(result.r(s, j), model.r(j) * (1 + (j ? -.02 : .03) * s),
                  1e-13);
      EXPECT_NEAR(result.fr(s, j), model.fr(j) + (j ? -200 : 100) * s, 1e-3);
    }
  model.probes(1) = model.probes(0);
  model.gain(1) = model.gain(0);
  model.coupling.row(1) = model.coupling.row(0);
  JointTimeStreamSolver degenerate(model);
  EXPECT_LT(degenerate.rank(), 4);
  auto failed = degenerate.solve(i, q);
  EXPECT_EQ(failed.flags(0), singular_response);
  EXPECT_TRUE(std::isnan(failed.r(0, 0)));
}

TEST(PhysicalSolver, JointRoutingFlagForbidsIndependentSolving) {
  ModelParamsTable model;
  model.channels = {0};
  model.f_in_hz = Eigen::VectorXd::Constant(1, 500e6);
  model.model = KidsSweepWithAffineGain::schema();
  model.parameters.resize(1, 9);
  model.parameters << 500e6, 500e6, 2e-5, 1e-5, 0., 1., 0., 0., 0.;
  model.fit_flags = {fit_joint_required};
  auto result =
      solve_timestream(Matrix::Constant(1, 1, 0.5), Matrix::Zero(1, 1),
                       TimeStreamSolver(model, model.channels));
  EXPECT_TRUE(std::isnan(result.r(0, 0)));
  EXPECT_EQ(result.flags(0, 0), invalid_model);
}

TEST(JointSolver, ConditioningWarningRetainsResultsAndConditionalNoise) {
  auto model = pair_model();
  model.coupling(0,1)=model.coupling(1,0)=0;
  JointTimeStreamSolver solver(model, 1e-8, 1.01);
  EXPECT_EQ(solver.flags(), condition_high);
  EXPECT_TRUE(solver.covariance().allFinite());
  EXPECT_TRUE((solver.noise_amplification().array() >= 1 - 1e-12).all());
  Matrix i(1, 2), q(1, 2);
  for (int k = 0; k < 2; ++k) {
    std::complex<double> z = 1;
    for (int j = 0; j < 2; ++j)
      z -= model.coupling(k, j) /
           std::complex<double>(model.r(j), model.probes(k) / model.fr(j) - 1);
    z *= model.gain(k);
    i(0, k) = z.real();
    q(0, k) = z.imag();
  }
  auto result = solver.solve(i, q);
  EXPECT_EQ(result.flags(0), condition_high);
  EXPECT_TRUE(result.r.allFinite());
  q(0, 0) = std::numeric_limits<double>::quiet_NaN();
  result = solver.solve(i, q);
  EXPECT_TRUE(result.flags(0) & nonfinite_input);
  EXPECT_TRUE(std::isnan(result.r(0, 0)));
}

TEST(JointConsumer, LabelsSelectionsAndSourceVetoSurvivePreparedCalibration) {
  ModelParamsTable table;
  table.channels = {17, 3};
  table.model = KidsSweepWithAffineGain::schema();
  auto model = pair_model();
  model.coupling(0,1)=model.coupling(1,0)=0;
  table.f_in_hz = model.probes;
  table.parameters =
      Matrix::Constant(2, 9, std::numeric_limits<double>::quiet_NaN());
  table.fit_flags = {fit_joint_required, fit_joint_required};
  JointCalibration group;
  group.group_id = "pair";
  group.gain_family = "affine";
  group.noise_source = "test covariance";
  group.channels = table.channels;
  group.resonator_ids = {"left", "right"};
  group.model = model;
  table.joint_models = {group};
  Matrix i(2, 2), q(2, 2);
  for (Index k = 0; k < 2; ++k) {
    std::complex<double> z = 1.;
    for (Index j = 0; j < 2; ++j)
      z -= model.coupling(k, j) /
           std::complex<double>(model.r(j), model.probes(k) / model.fr(j) - 1);
    z *= model.gain(k);
    i.col(k).setConstant(z.real());
    q.col(k).setConstant(z.imag());
  }
  auto baseline =
      solve_timestream(i, q, TimeStreamSolver(table, table.channels));
  ASSERT_EQ(baseline.joint.size(), 1);
  EXPECT_EQ(baseline.joint[0].rank, 4);
  EXPECT_TRUE(
      baseline.r.array().isNaN().all()); // no implicit primary substitution
  Matrix ir = i.rowwise().reverse(), qr = q.rowwise().reverse();
  auto reordered = solve_timestream(
      ir, qr, TimeStreamSolver(table, std::vector<Index>{3, 17}));
  EXPECT_TRUE(baseline.joint[0].r.isApprox(reordered.joint[0].r, 0));
  EXPECT_TRUE(baseline.joint[0].x.isApprox(reordered.joint[0].x, 0));
  auto missing =
      solve_timestream(Matrix(i.leftCols(1)), Matrix(q.leftCols(1)),
                       TimeStreamSolver(table, std::vector<Index>{17}));
  ASSERT_EQ(missing.joint.size(), 1);
  EXPECT_EQ(missing.joint[0].rank, 2);
  EXPECT_TRUE(missing.joint[0].r.array().isNaN().all());
  EXPECT_TRUE((missing.joint[0].flags == singular_response).all());
  table.joint_models[0].fit_flag = fit_unusable;
  auto veto = solve_timestream(i, q, TimeStreamSolver(table, table.channels));
  EXPECT_TRUE(veto.joint[0].r.array().isNaN().all());
  EXPECT_TRUE((veto.joint[0].flags == invalid_model).all());
  table.joint_models[0].channels[0] = 500;
  EXPECT_THROW(TimeStreamSolver(table, table.channels), Error);
}


TEST(PhysicalSolver, FixedDriveSolvingRecoversLoadingAndRejectsUnstableSamples) {
  for (bool delay : {false, true}) {
    ModelParamsTable model;
    model.channels = {17};
    model.f_in_hz = Eigen::VectorXd::Constant(1, 500e6);
    model.model = delay ? KidsSweepWithDelayGain::schema(2) : KidsSweepWithAffineGain::schema(2);
    const double r_cal = 2e-5, b = 2 * .4 * r_cal * r_cal * r_cal;
    model.parameters.resize(1, 10);
    model.parameters << 500e6, 500e6, r_cal, 1e-5, 2e-6, 2., 1., 0., 0., b;
    Matrix i(4,1), q(4,1);
    const double losses[]{r_cal, r_cal*1.2, -r_cal, r_cal*.4};
    const double driven[]{r_cal*4, -r_cal*3, r_cal, -r_cal*.4};
    for (int k=0;k<4;++k) {
      const auto z=std::complex<double>(2,1)*(1.-std::complex<double>(1e-5,2e-6)/std::complex<double>(losses[k],driven[k]));
      i(k,0)=z.real(); q(k,0)=z.imag();
    }
    auto result=solve_timestream(i,q,TimeStreamSolver(model,model.channels));
    for (int k=0;k<2;++k) {
      EXPECT_EQ(result.flags(k,0),valid);
      EXPECT_NEAR(result.r(k,0),losses[k],1e-18);
      EXPECT_NEAR(result.x(k,0),driven[k]-b/(losses[k]*losses[k]+driven[k]*driven[k]),1e-18);
    }
    EXPECT_TRUE(result.flags(2,0)&outside_domain);
    EXPECT_TRUE(result.flags(3,0)&unstable_response);
    EXPECT_TRUE(std::isnan(result.x(2,0)));
    EXPECT_TRUE(std::isnan(result.r(3,0)));
    model.parameters(0,9)=-b;
    EXPECT_EQ(solve_timestream(i,q,TimeStreamSolver(model,model.channels)).flags(0,0),invalid_model);
  }
}

TEST(JointSolver, CompetingSolutionsRemainAmbiguousDespiteFullReferenceRank) {
  auto model=pair_model();
  JointTimeStreamSolver solver(model, 1e-8, std::numeric_limits<double>::infinity(), false);
  Eigen::VectorXd response; Matrix jac;
  solver.response(Eigen::VectorXd::Zero(4),response,jac);
  Matrix i=response.head(2).transpose(),q=response.tail(2).transpose();
  const auto solved=solver.solve(i,q);
  EXPECT_EQ(solver.rank(),4);
  EXPECT_EQ(solved.flags(0),ambiguous_solution);
  EXPECT_TRUE(solved.r.array().isNaN().all());
}

TEST(JointSolver, OverdeterminedNonlinearStatesUseFixedDriveAndFullJacobian) {
  JointModel model;
  model.probes.resize(3); model.probes<<500e6,500.03e6,500.06e6;
  model.fr.resize(2); model.fr<<500.005e6,500.025e6;
  model.r.resize(2); model.r<<3e-5,4e-5;
  model.b=(2*.4*model.r.array().cube()).matrix();
  model.gain.resize(3); model.gain<<std::complex<double>(2,3),std::complex<double>(3,-2),std::complex<double>(4,1);
  model.coupling.resize(3,2);
  model.coupling<<std::complex<double>(2e-5,1e-6),std::complex<double>(1e-5,-1e-6),
    std::complex<double>(1e-5,2e-6),std::complex<double>(2e-5,1e-6),
    std::complex<double>(3e-5,2e-6),std::complex<double>(.4e-5,-1e-6);
  model.iq_covariance=Matrix::Identity(6,6)*1e-6;
  JointTimeStreamSolver solver(model);
  Eigen::VectorXd state(4),response; state<<.02,.03,.01,-.02; Matrix jac;
  solver.response(state,response,jac);
  for(Index j=0;j<4;++j) {
    auto lo=state.eval(),hi=state.eval();lo(j)-=1e-5;hi(j)+=1e-5;
    Eigen::VectorXd a,b;Matrix unused;solver.response(lo,a,unused);solver.response(hi,b,unused);
    EXPECT_TRUE(jac.col(j).isApprox((b-a)/(2e-5),3e-5));
  }
  Matrix i=response.head(3).transpose(),q=response.tail(3).transpose();
  const auto solved=solver.solve(i,q);
  EXPECT_EQ(solved.flags(0),valid);
  for(Index j=0;j<2;++j) {
    EXPECT_NEAR(solved.r(0,j),model.r(j)*(1+state(2*j)),1e-12);
    EXPECT_NEAR(solved.fr(0,j),model.fr(j)*(1+2*model.r(j)*state(2*j+1)),.02);
  }
}

TEST(JointSolver, SweepAnchorContinuityChunksAndGaps) {
  auto model=pair_model(); model.coupling(0,1)=model.coupling(1,0)=0;
  JointTimeStreamSolver solver(model);
  Matrix i(30,2),q(30,2),truth(30,2);
  for (Index k=0;k<30;++k) {
    Eigen::VectorXd state=Eigen::VectorXd::Zero(4),y; Matrix jac;
    state(1)=state(3)=-.2+.9*k/29;
    solver.response(state,y,jac);
    i.row(k)=y.head(2).transpose(); q.row(k)=y.tail(2).transpose();
    truth.row(k)=(model.fr.array()*(1+2*model.r.array()*state(1))).matrix().transpose();
  }
  auto full=solver.solve(i,q);
  EXPECT_TRUE((full.flags==valid).all());
  EXPECT_LT((full.fr-truth).cwiseAbs().maxCoeff(),.02);
  for (Index chunk:{1,7,40}) {
    JointSolveCheckpoint checkpoint;
    for (Index k=0;k<30;k+=chunk) {
      Index count=std::min(chunk,30-k);
      auto part=solver.solve(i.middleRows(k,count),q.middleRows(k,count),1.,&checkpoint);
      EXPECT_TRUE((part.flags==valid).all());
      EXPECT_TRUE(part.fr.isApprox(full.fr.middleRows(k,count),0));
    }
  }
  auto distant=solver.solve(i.bottomRows(1),q.bottomRows(1));
  EXPECT_EQ(distant.flags(0),outside_domain);
  EXPECT_TRUE(distant.fr.array().isNaN().all());
  // A finite invalid sample retains the prior state; a gap discards it.
  auto changed=i; changed.row(10).setConstant(1e8);
  auto rejected=solver.solve(changed,q);
  EXPECT_NE(rejected.flags(10),valid); EXPECT_EQ(rejected.flags(11),valid);
  changed=i; changed.row(28).setConstant(std::numeric_limits<double>::quiet_NaN());
  auto gap=solver.solve(changed,q);
  EXPECT_EQ(gap.flags(28),nonfinite_input); EXPECT_EQ(gap.flags(29),outside_domain);
  std::vector<bool> reset(30,false);reset[29]=true;
  EXPECT_EQ(solver.solve(i,q,1.,nullptr,reset).flags(29),outside_domain);
  EXPECT_THROW(solver.solve(i,q,1.,nullptr,{true}),Error);
  EXPECT_THROW(JointTimeStreamSolver(model,1e-8,1e9,true,0),Error);
}

TEST(JointSolver, SweepAnchorDoesNotResolveMultipleAdmissibleSolutions) {
  auto model=pair_model();
  // A deliberately broad prior retains the competing full-rank solution.
  JointTimeStreamSolver solver(model,1e-8,1e9,true,10.);
  Eigen::VectorXd y;Matrix jac;solver.response(Eigen::VectorXd::Zero(4),y,jac);
  Matrix i=y.head(2).transpose(),q=y.tail(2).transpose();
  auto result=solver.solve(i,q);
  EXPECT_EQ(result.flags(0),ambiguous_solution);
  EXPECT_TRUE(result.r.array().isNaN().all());
}

TEST(PhysicalSolver, NumericalAcceptanceRetainsFinitePolicyFailuresAndAllFlags) {
  ModelParamsTable table; table.channels={17};
  table.f_in_hz=Eigen::VectorXd::Constant(1,500e6);
  const double r0=2e-5,b=2*.4*r0*r0*r0;
  table.model=KidsSweepWithAffineGain::schema(2);
  table.parameters.resize(1,10);
  table.parameters<<500e6,500e6,r0,1e-5,2e-6,2.,1.,0.,0.,b;
  TimeStreamSolver cal(table,table.channels);
  Matrix I(4,1),Q(4,1),X(4,1),R(4,1),XN(4,1),RN(4,1); Mask flags(4,1),fn(4,1); SolveWorkspace w;
  const double loss[]{-r0,.4*r0,r0,r0},xp[]{r0,-.4*r0,r0,r0};
  for(int k=0;k<4;++k) {
    auto z=std::complex<double>(2.,1.)*(1.-std::complex<double>(1e-5,2e-6)/std::complex<double>(loss[k],xp[k]));
    if(k==2) z={std::numeric_limits<double>::quiet_NaN(),0.};
    if(k==3) z={2.,1.};
    I(k,0)=z.real();Q(k,0)=z.imag();
  }
  solve_into(I,Q,cal,1.,X,R,flags,w);
  solve_into(I,Q,cal,1.,XN,RN,fn,w,SampleAcceptance::numerical);
  EXPECT_EQ(flags,fn);
  EXPECT_TRUE(flags(0,0)&outside_domain); EXPECT_TRUE(flags(1,0)&unstable_response);
  for(int k=0;k<2;++k) { EXPECT_TRUE(std::isnan(X(k,0)));EXPECT_TRUE(std::isfinite(XN(k,0))); EXPECT_NEAR(RN(k,0),loss[k],1e-15); }
  for(int k=2;k<4;++k) EXPECT_TRUE(std::isnan(XN(k,0)));
  EXPECT_THROW(parse_sample_acceptance("ignore_everything"),std::invalid_argument);
}
