/*
 * Copyright 2011 ECMWF
 *
 * This software was developed at ECMWF for evaluation
 * and may be used for academic and research purposes only.
 * The software is provided as is without any warranty.
 *
 * This software can be used, copied and modified but not
 * redistributed or sold. This notice must be reproduced
 * on each copy made.
 */

#ifndef OOPS_TEST_SUITE_VARIATIONAL_FIXTURE_H_
#define OOPS_TEST_SUITE_VARIATIONAL_FIXTURE_H_

#include <boost/shared_ptr.hpp>
#include <boost/scoped_ptr.hpp>
#include <boost/pointer_cast.hpp>
#include <boost/ptr_container/ptr_vector.hpp>
#include <boost/test/unit_test.hpp>

#include "eckit/config/LocalConfiguration.h"
#include "util/Logger.h"
#include "util/DateTime.h"
#include "util/Duration.h"

#include "oops/assimilation/ControlVariable.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/JqTerm.h"
#include "oops/assimilation/DualVector.h"
#include "oops/assimilation/HMatrix.h"
#include "oops/assimilation/HtMatrix.h"
#include "oops/assimilation/State4D.h"
#include "oops/assimilation/Increment4D.h"
#include "oops/assimilation/CostJb4D.h"
#include "oops/base/Departures.h"
#include "oops/base/Observations.h"
#include "oops/base/Observer.h"
#include "oops/base/ObserverTL.h"
#include "oops/base/ObserverAD.h"
#include "oops/base/StateInfo.h"
#include "oops/base/TrajectorySaver.h"
#include "oops/interface/Increment.h"
#include "oops/interface/State.h"
#include "oops/interface/Geometry.h"
#include "oops/interface/Variables.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/PostProcessorTL.h"
#include "oops/base/PostProcessorAD.h"
#include "oops/base/ModelSpaceCovarianceBase.h"
#include "oops/base/GeneralizedDepartures.h"
#include "oops/interface/ObsErrorCovariance.h"
#include "oops/interface/ModelAuxControl.h"
#include "oops/interface/ModelAuxCovariance.h"
#include "oops/interface/ModelAuxIncrement.h"
#include "oops/interface/LinearModel.h"
#include "oops/interface/Model.h"
#include "oops/interface/ObsAuxIncrement.h"
#include "oops/interface/ObsAuxCovariance.h"
#include "oops/interface/ObservationSpace.h"
#include "oops/interface/ObsOperator.h"
#include "oops/interface/ObsVector.h"
#include "oops/assimilation/CostJo.h"

#include "oops/assimilation/instantiateCostFactory.h"
#include "oops/assimilation/instantiateMinFactory.h"
#include "oops/base/instantiateCovarFactory.h"

namespace test {

/*!
 *  This class gives access to input datas for the whole test suite. These
 *  datas are calculated once.
 */
template<typename MODEL> class TestSuiteVariationalFixture {
public:
  typedef eckit::LocalConfiguration Config_;
  typedef oops::Geometry<MODEL> Geometry_;
  typedef oops::Variables<MODEL> Variables_;
  typedef oops::ModelAuxControl<MODEL> ModelAuxCtrl_;
  typedef oops::ModelAuxCovariance<MODEL> ModelAuxCovar_;
  typedef oops::ModelAuxIncrement<MODEL> ModelAuxIncrement_;
  typedef oops::LinearModel<MODEL> LinearModel_;
  typedef oops::Model<MODEL> Model_;
  typedef oops::ObsAuxIncrement<MODEL> ObsAuxIncr_;
  typedef oops::ObsAuxControl<MODEL> ObsAuxCtrl_;
  typedef oops::ObsAuxCovariance<MODEL> ObsAuxCovar_;
  typedef oops::Increment<MODEL> Increment_;
  typedef oops::Increment4D<MODEL> Increment4D_;
  typedef oops::State<MODEL> State_;
  typedef oops::State4D<MODEL> State4D_;
  typedef oops::CostJb4D<MODEL> CostJb4D_;
  typedef oops::Departures<MODEL> Departures_;
  typedef oops::Observations<MODEL> Observations_;
  typedef oops::ObsVector<MODEL> ObsVector_;
  typedef oops::ObservationSpace<MODEL> ObservationSpace_;
  typedef oops::ObsOperator<MODEL> ObsOperator_;
  typedef oops::LinearObsOperator<MODEL> LinearObsOperator_;
  typedef oops::ObsErrorCovariance<MODEL> ObsErrorCovariance_;
  typedef oops::ModelSpaceCovarianceBase<MODEL> ModelSpaceCovarianceBase_;
  typedef oops::ControlIncrement<MODEL> CtrlInc_;
  typedef oops::ControlVariable<MODEL> ControlVariable_;
  typedef oops::DualVector<MODEL> DepartVector_;
  typedef oops::HMatrix<MODEL> HMatrix_;
  typedef oops::HtMatrix<MODEL> HtMatrix_;
  typedef oops::CostFunction<MODEL> CostFunction_;
  typedef oops::CostJo<MODEL> CostJo_;
  typedef oops::CostFactory<MODEL> CostFactory_;
  typedef oops::TrajectorySaver<MODEL> TrajectorySaver_;

  typedef oops::PostProcessorTL<Increment_> PostProcessorTL_;
  typedef oops::PostProcessorAD<Increment_> PostProcessorAD_;
  typedef oops::ObserverTL<MODEL, Increment_> ObserverTL_;
  typedef boost::shared_ptr<ObserverTL_> PtrObserverTL_;
  typedef oops::ObserverAD<MODEL, Increment_> ObserverAD_;
  typedef boost::shared_ptr<ObserverAD_> PtrObserverAD_;
  typedef oops::PostProcessor<State_> PostProcessor_;
  typedef oops::Observer<MODEL, State_> Observer_;

  // -----------------------------------------------------------------------------
  TestSuiteVariationalFixture() {
    //BOOST_TEST_MESSAGE("Ctor TestSuiteVariationalFixture");
  }

  // -----------------------------------------------------------------------------
  ~TestSuiteVariationalFixture() {
    //BOOST_TEST_MESSAGE("Dtor TestSuiteVariationalFixture");
  }

  // -----------------------------------------------------------------------------
  const util::DateTime & start() {
    return *getInstance().start_;
  }

  // -----------------------------------------------------------------------------
  const util::DateTime & end() {
    return *getInstance().end_;
  }

  // -----------------------------------------------------------------------------
  const util::Duration & length() {
    return *getInstance().fclen_;
  }

  // -----------------------------------------------------------------------------
  const State_ & state() {
    return *getInstance().state_;
  }

  // -----------------------------------------------------------------------------
  const Increment_ & increment() {
    return *getInstance().increment_;
  }

  // -----------------------------------------------------------------------------
  const ModelSpaceCovarianceBase_ & B() {
    return *getInstance().B_;
  }

  // -----------------------------------------------------------------------------
  const Config_ & getConfig() {
    return *getInstance().config_;
  }

  // -----------------------------------------------------------------------------
  const ModelAuxCtrl_ & getModelErr() {
    return *getInstance().moderr_;
  }

  // -----------------------------------------------------------------------------
  const Model_ & getModel() {
    return *getInstance().model_;
  }

  // -----------------------------------------------------------------------------
  boost::ptr_vector<LinearModel_> & TLM() {
    return getInstance().tlm_;
  }

  // -----------------------------------------------------------------------------
  LinearModel_ & getTLM(const unsigned i = 0) {
    return getInstance().tlm_[i];
  }

  // -----------------------------------------------------------------------------
  const Geometry_ & getResolution() {
    return *getInstance().resol_;
  }

  // -----------------------------------------------------------------------------
  const ObservationSpace_ & obspace() {
    return *getInstance().obspace_;
  }

  // -----------------------------------------------------------------------------
  const Observations_ & yobs() {
    return *getInstance().obs_;
  }

  // -----------------------------------------------------------------------------
  const ObsOperator_ & hop() {
    return *getInstance().hop_;
  }

  // -----------------------------------------------------------------------------
  const boost::shared_ptr<LinearObsOperator_> & hoptlad() {
    return getInstance().hoptlad_;
  }

  // -----------------------------------------------------------------------------
  const ObsErrorCovariance_ & R() {
    return *getInstance().R_;
  }

  // -----------------------------------------------------------------------------
  const ObsAuxCtrl_ & obias() {
    return *getInstance().obsbias_;
  }

  // -----------------------------------------------------------------------------
  const CostJo_ & Jo() {
    return *getInstance().Jo_;
  }

  // -----------------------------------------------------------------------------
  void randomize(Departures_ & dy) {
    R().randomize(dy);
  }

  // -----------------------------------------------------------------------------
  void randomize(Increment_ & dx) {
    B().randomize(dx);
  }

  // -----------------------------------------------------------------------------
  boost::shared_ptr<Observations_> Hmult3D(const State_ & xx,
      const bool with_traj = false) {
    oops::PostProcessor<State_> post;

    util::Duration tstep("PT6H");
    boost::shared_ptr<Observer_> pp;
    if (with_traj) {
      pp.reset(
          new Observer_(obspace(), hop(), yobs(), obias(), tstep, false,
              hoptlad()));
    } else {
      pp.reset(new Observer_(obspace(), hop(), yobs(), obias(), tstep));
    }
    post.enrollProcessor(pp);

    if (with_traj) {
      TLM().clear();
      const Config_ tlmConf(getConfig(), "linear_model");
      post.enrollProcessor(
          new TrajectorySaver_(xx, tlmConf, getResolution(), getModelErr(),
              TLM()));
    }

    post.initialize(xx, end(), tstep);
    post.process(xx);
    post.finalize(xx);

    boost::shared_ptr<Observations_> yequ(pp->release());

    return yequ;
  }

  // -----------------------------------------------------------------------------
  boost::shared_ptr<Observations_> Hmult(const State_ & xx,
      const bool with_traj = false) {
    oops::PostProcessor<State_> post;
    State_ xstart(xx);

    util::Duration tstep("PT1H");
    boost::shared_ptr<Observer_> pp;
    if (with_traj) {
      pp.reset(
          new Observer_(obspace(), hop(), yobs(), obias(), tstep, false,
              hoptlad()));
    } else {
      pp.reset(new Observer_(obspace(), hop(), yobs(), obias(), tstep));
    }
    post.enrollProcessor(pp);

    if (with_traj) {
      TLM().clear();
      const Config_ tlmConf(getConfig(), "linear_model");
      post.enrollProcessor(
          new TrajectorySaver_(xstart, tlmConf, getResolution(), getModelErr(),
              TLM()));
    }

    getModel().forecast(xstart, getModelErr(), length(), post);
    boost::shared_ptr<Observations_> yequ(pp->release());

    return yequ;
  }

  // -----------------------------------------------------------------------------
  boost::shared_ptr<Departures_> Hmult(const Increment_ & dx) {
    oops::PostProcessor<Increment_> post;
    PostProcessorTL_ cost;
    ModelAuxIncrement_ modaux(getResolution(), getConfig());
    const Config_ biasConfig(getConfig(), "ObsBias");
    ObsAuxIncr_ obsaux(biasConfig);
    util::Duration tslot("PT1H");
    Increment_ dx0(dx);

    PtrObserverTL_ obstl(
        new ObserverTL_(obspace(), *hoptlad(), yobs(), obsaux, tslot, false));
    cost.enrollProcessor(obstl);

    getTLM().forecastTL(dx0, modaux, length(), post, cost);

    boost::shared_ptr<Departures_> dy(obstl->releaseOutputFromTL());
    return dy;
  }

  // -----------------------------------------------------------------------------
  boost::shared_ptr<Departures_> Hmult3D(const Increment_ & dx) {
    oops::PostProcessor<Increment_> post;
    PostProcessorTL_ cost;
    ModelAuxIncrement_ modaux(getResolution(), getConfig());
    const Config_ biasConfig(getConfig(), "ObsBias");
    ObsAuxIncr_ obsaux(biasConfig);
    util::Duration tslot("PT6H");
    Increment_ dx0(dx);

    PtrObserverTL_ obstl(
        new ObserverTL_(obspace(), *hoptlad(), yobs(), obsaux, tslot, false));
    cost.enrollProcessor(obstl);

    getTLM().forecastTL(dx0, modaux, util::Duration(0), post, cost, true);

    boost::shared_ptr<Departures_> dy(obstl->releaseOutputFromTL());

    return dy;
  }

  // -----------------------------------------------------------------------------
  void Htmult3D(boost::shared_ptr<Departures_> dy, Increment_ & dx) {
    oops::PostProcessor<Increment_> post;
    PostProcessorAD_ cost;
    ModelAuxIncrement_ modaux(getResolution(), getConfig());
    const Config_ biasConfig(getConfig(), "ObsBias");
    ObsAuxIncr_ obsaux(biasConfig);
    util::Duration tslot("PT6H");

    PtrObserverAD_ obsad(
        new ObserverAD_(obspace(), *hoptlad(), dy, obsaux, tslot, false));
    cost.enrollProcessor(obsad);

    getTLM().forecastAD(dx, modaux, util::Duration(0), post, cost);
  }

  // -----------------------------------------------------------------------------
  void Htmult(boost::shared_ptr<Departures_> dy, Increment_ & dx) {
    oops::PostProcessor<Increment_> post;
    PostProcessorAD_ cost;
    ModelAuxIncrement_ modaux(getResolution(), getConfig());
    const Config_ biasConfig(getConfig(), "ObsBias");
    ObsAuxIncr_ obsaux(biasConfig);
    util::Duration tslot("PT1H");
    dx.updateTime(length());

    PtrObserverAD_ obsad(
        new ObserverAD_(obspace(), *hoptlad(), dy, obsaux, tslot, false));
    cost.enrollProcessor(obsad);

    getTLM().forecastAD(dx, modaux, length(), post, cost);
  }


  // -----------------------------------------------------------------------------
  void propagate(State_ & xx, const bool with_traj = false) {
    oops::PostProcessor<State_> post;

    if (with_traj) {
      TLM().clear();
      const Config_ tlmConf(getConfig(), "linear_model");
      post.enrollProcessor(
          new TrajectorySaver_(xx, tlmConf, getResolution(), getModelErr(),
              TLM()));
    }
    getModel().forecast(xx, getModelErr(), length(), post);
    return;
  }

  // -----------------------------------------------------------------------------
  void propagate(Increment_ & dx) {
    oops::PostProcessor<Increment_> post;
    PostProcessorTL_ cost;
    ModelAuxIncrement_ modaux(getResolution(), getConfig());
    getTLM().forecastTL(dx, modaux, length(), post, cost);
    return;
  }

  // -----------------------------------------------------------------------------
  void propagate_ad(Increment_ & dx) {
    dx.updateTime(length());
    oops::PostProcessor<Increment_> post;
    PostProcessorAD_ cost;
    ModelAuxIncrement_ modaux(getResolution(), getConfig());
    getTLM().forecastAD(dx, modaux, length(), post, cost);
    return;
  }

// -----------------------------------------------------------------------------
  void setup(const eckit::Configuration & fullConfig) {
    config_.reset(new eckit::LocalConfiguration(fullConfig));

    oops::instantiateCostFactory<MODEL>();
    oops::instantiateCovarFactory<MODEL>();
    oops::instantiateMinFactory<MODEL>();

    fclen_.reset(new util::Duration(fullConfig.getString("window_length")));
    start_.reset(new util::DateTime(fullConfig.getString("window_begin")));
    end_.reset(new util::DateTime(*start_));
    *end_ += *fclen_;

    //  Setup resolution
    const Config_ resolConfig(fullConfig, "resolution");
    resol_.reset(new Geometry_(resolConfig));

    //  Setup model
    const Config_ modelConfig(fullConfig, "model");
    model_.reset(new Model_(*resol_, modelConfig));
    moderr_.reset(new ModelAuxCtrl_(*resol_, fullConfig));

    //  Setup variables
    const Config_ variablesConfig(fullConfig, "variables");
    const Variables_ var(variablesConfig);

    // Setup State
    const Config_ stateConf(fullConfig, "state");
    state_.reset(new State_(*resol_, *model_, stateConf));

    // Setup Observations
    if (fullConfig.has("Jo")) {
      const Config_ joConf(fullConfig, "Jo");
      Jo_.reset(new CostJo_(joConf, *start_, *end_, util::Duration(0)));

      const Config_ biasConfig(fullConfig, "ObsBias");
      obsbias_.reset(new ObsAuxCtrl_(biasConfig));

      const Config_ obsConfig(joConf, "Observation");
      obspace_.reset(new ObservationSpace_(obsConfig, *start_, *end_));
      hop_.reset(new ObsOperator_(*obspace_, obsConfig));
      hoptlad_.reset(new LinearObsOperator_(*hop_));

      obs_.reset(new Observations_(*obspace_));
      obs_->read(obsConfig);
      const Config_ rConfig(joConf, "Covariance");
      R_.reset(new ObsErrorCovariance_(*obspace_, rConfig));
      R_->linearize(*obs_);
    }

    // Setup Bmat
    if (fullConfig.has("Jb")) {
      const Config_ jbConf(fullConfig, "Jb");
      B_.reset(
          oops::CovarianceFactory<MODEL>::create(jbConf, *resol_, var,
              *state_));
      B_->linearize(*state_, *resol_);
    }

//  Setup variables
    const Config_ linearVariablesConfig(fullConfig, "linear_variables");
    const Variables_ linvar(linearVariablesConfig);
    increment_.reset(new Increment_(*resol_, linvar, *start_));
    increment_->zero();

  }

private:

  /* This singleton must be attribute of the Run object, so that
   * all objects will be destroyed in the right order. Especially before
   * MPI finalizing. */
  TestSuiteVariationalFixture & getInstance();

  boost::scoped_ptr<util::Duration> fclen_;
  boost::scoped_ptr<util::DateTime> start_;
  boost::scoped_ptr<util::DateTime> end_;
  boost::scoped_ptr<Config_> config_;
  boost::scoped_ptr<Geometry_> resol_;
  boost::scoped_ptr<Model_> model_;

  boost::ptr_vector<LinearModel_> tlm_;

  boost::scoped_ptr<State_> state_;
  boost::scoped_ptr<Increment_> increment_;
  boost::scoped_ptr<ModelSpaceCovarianceBase_> B_;
  boost::scoped_ptr<ModelAuxCtrl_> moderr_;

  boost::scoped_ptr<ObservationSpace_> obspace_;
  boost::scoped_ptr<Observations_> obs_;
  boost::scoped_ptr<ObsOperator_> hop_;
  boost::scoped_ptr<ObsErrorCovariance_> R_;
  boost::scoped_ptr<ObsAuxCtrl_> obsbias_;
  boost::scoped_ptr<CostJo_> Jo_;
  boost::shared_ptr<LinearObsOperator_> hoptlad_;

};

template<typename MODEL>
TestSuiteVariationalFixture<MODEL> & TestSuiteVariationalFixture<MODEL>::getInstance() {
  extern TestSuiteVariationalFixture<MODEL>& getGlobalFixture();
  return getGlobalFixture();
}

}
#endif
