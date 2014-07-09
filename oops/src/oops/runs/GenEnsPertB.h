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

#ifndef OOPS_RUNS_GENENSPERTB_H_
#define OOPS_RUNS_GENENSPERTB_H_

#include <sstream>
#include <string>

#include <boost/scoped_ptr.hpp>

#include "logger/Logger.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/ModelState.h"
#include "oops/base/ModelSpaceCovarianceBase.h"
#include "oops/base/StateWriter.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"

namespace oops {

template <typename MODEL> class GenEnsPertB {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::ModelAuxControl       ModelAuxCtrl_;
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::State                 State_;

 public:
// -----------------------------------------------------------------------------
  GenEnsPertB() {}
// -----------------------------------------------------------------------------
  ~GenEnsPertB() {}
// -----------------------------------------------------------------------------
  int execute(const util::Config & fullConfig) {
//  Setup resolution
    const util::Config resolConfig(fullConfig, "resolution");
    const Geometry_ resol(resolConfig);

//  Setup ModelConfig_
    const util::Config modelConfig(fullConfig, "model");
    const ModelConfig_ model(resol, modelConfig);

//  Setup initial state
    const util::Config initialConfig(fullConfig, "initial");
    LOG(Configs) << "Initial configuration is:\n" << initialConfig;
    ModelState<MODEL> xx(model, initialConfig);
    LOGS(Info, Test) << "Initial state:" << xx;

//  Setup augmented state
    ModelAuxCtrl_ moderr(initialConfig, resol);

//  Setup times
    const util::Duration fclength(fullConfig.getData("forecast_length"));
    const util::DateTime bgndate(xx.validTime());
    const util::DateTime enddate(bgndate + fclength);
    LOG(Info) << "Running forecast from " << bgndate << " to " << enddate;

//  Setup B matrix
    const util::Config covar(fullConfig, "Covariance");
    boost::scoped_ptr< ModelSpaceCovarianceBase<MODEL> >
      Bmat(CovarianceFactory<MODEL>::create(covar, resol));
    Bmat->linearize(xx, resol);

//  Generate perturbed states
    boost::scoped_ptr<Increment_> dx(Bmat->newIncrement());
    const int members = fullConfig.getInt("members");
    for (int jm = 0; jm < members; ++jm) {
      Bmat->randomize(*dx);
      ModelState<MODEL> xp(xx);
      xp += *dx;

//    Setup forecast outputs
      PostProcessor<State_> post;

      util::Config conf(fullConfig);
      conf.addElement("output", "member");
      conf.setElement("output/member", jm+1);
      const util::Config outConfig(conf, "output");

      post.enrollProcessor(new StateWriter<State_>(bgndate, outConfig));

//    Run forecast
      xp.forecast(moderr, fclength, post);
      LOGS(Info, Test) << "Member " << jm << " final state:\n" << xp;
    }
    return 0;
  }
// -----------------------------------------------------------------------------
};

}  // namespace oops
#endif  // OOPS_RUNS_GENENSPERTB_H_
