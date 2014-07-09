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

#ifndef OOPS_RUNS_ENSFORECASTS_H_
#define OOPS_RUNS_ENSFORECASTS_H_

#include <string>

#include "logger/Logger.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/ModelState.h"
#include "oops/base/StateInfo.h"
#include "oops/base/StateWriter.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"

namespace oops {

template <typename MODEL> class Forecast {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::ModelAuxControl       ModelAuxCtrl_;
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::State                 State_;

 public:
// -----------------------------------------------------------------------------
  Forecast() {}
// -----------------------------------------------------------------------------
  ~Forecast() {}
// -----------------------------------------------------------------------------
  int execute(const util::Config & fullConfig) {
//  Setup resolution
    const util::Config resolConfig(fullConfig, "resolution");
    const Geometry_ resol(resolConfig);

//  Setup ModelConfig_
    const util::Config modelConfig(fullConfig, "model");
    const ModelConfig_ model(resol, modelConfig);

    unsigned nm = fullConfig.getElementSize("member");
    for (unsigned jj = 0; jj < nm; ++jj) {
//    Setup initial state
      const util::Config initialConfig(fullConfig, "member", jj);
      LOG(Configs) << "Initial configuration is:\n" << initialConfig;
      ModelState<MODEL> xx(model, initialConfig);
      LOGS(Info, Test) << "Initial state:" << xx;

//    Setup augmented state
      ModelAuxCtrl_ moderr(initialConfig);

//    Setup times
      const util::Duration fclength(fullConfig.getData("forecast_length"));
      const util::DateTime bgndate(xx.validTime());
      const util::DateTime enddate(bgndate + fclength);
      LOG(Info) << "Running forecast " << jj << " from " << bgndate << " to " << enddate;

//    Setup forecast outputs
      PostProcessor<State_> post;

      const util::Config prtConfig(fullConfig, "prints", true);
      post.enrollProcessor(new StateInfo<State_>("fc", prtConfig));

      const util::Config outConfig(fullConfig, "output");
      post.enrollProcessor(new StateWriter<State_>(bgndate, outConfig));

//    Run forecast
      xx.forecast(moderr, fclength, post);

      LOGS(Info, Test) << "Final state " << jj << " : " << xx;
    }
    return 0;
  }
// -----------------------------------------------------------------------------
};

}  // namespace oops
#endif  // OOPS_RUNS_ENSFORECASTS_H_
