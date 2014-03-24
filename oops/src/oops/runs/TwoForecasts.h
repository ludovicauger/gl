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

#ifndef OOPS_RUNS_TWOFORECASTS_H_
#define OOPS_RUNS_TWOFORECASTS_H_

#include <string>

#include "logger/Logger.h"
#include "oops/base/Geometry.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/ModelState.h"
#include "oops/base/StateInfo.h"
#include "oops/base/StateWriter.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"

namespace oops {

template <typename MODEL> class TwoForecasts {
  typedef typename MODEL::ModelAuxControl       ModelAuxCtrl_;
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::State                 State_;

 public:
// -----------------------------------------------------------------------------
  TwoForecasts() {}
// -----------------------------------------------------------------------------
  ~TwoForecasts() {}
// -----------------------------------------------------------------------------
  int execute(const util::Config & fullConfig) {
//  Setup resolution
    const util::Config resolConfig(fullConfig, "resolution");
    const Geometry resol(resolConfig);

//  Setup ModelConfig_
    const util::Config modelConfig(fullConfig, "model");
    const ModelConfig_ model(resol, modelConfig);

//  Setup initial state
    const util::Config initialConf1(fullConfig, "initial1");
    LOG(Configs) << "Initial configuration is:\n" << initialConf1;
    ModelState<MODEL> xx1(model, initialConf1);
    LOGS(Info, Test) << "Initial state:" << xx1;

//  Setup augmented state
    ModelAuxCtrl_ moderr(initialConf1);

//  Setup times
    const util::Duration fclength(fullConfig.getData("forecast_length"));
    const util::DateTime bgndate(xx1.validTime());
    const util::DateTime enddate(bgndate + fclength);
    LOG(Info) << "Running forecast from " << bgndate << " to " << enddate;

//  Setup forecast outputs
    PostProcessor<State_> post;

    const util::Config prtConfig(fullConfig, "prints", true);
    post.enrollProcessor(new StateInfo<State_>("fc", prtConfig));

    const util::Config outConfig(fullConfig, "output");
    post.enrollProcessor(new StateWriter<State_>(bgndate, outConfig));

//  Run forecast
    xx1.forecast(moderr, fclength, post);

    LOGS(Info, Test) << "Final state:" << xx1;

//  Setup another initial state
    const util::Config initialConf2(fullConfig, "initial2");
    LOG(Configs) << "Initial configuration is:\n" << initialConf2;
    ModelState<MODEL> xx2(model, initialConf2);
    LOGS(Info, Test) << "Another initial state:" << xx2;

//  Run forecast
    xx2.forecast(moderr, fclength, post);

    LOGS(Info, Test) << "Another final state:" << xx2;

    return 0;
  }
// -----------------------------------------------------------------------------
};

}  // namespace oops
#endif  // OOPS_RUNS_TWOFORECASTS_H_
