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

#ifndef OOPS_RUNS_HOFX_H_
#define OOPS_RUNS_HOFX_H_

#include <string>
#include <vector>

#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>

#include "logger/Logger.h"
#include "oops/base/Observations.h"
#include "oops/base/Observer.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/ModelState.h"
#include "oops/base/StateInfo.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"

namespace oops {

template <typename MODEL> class HofX {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::ModelAuxControl       ModelAuxCtrl_;
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::ObsAuxControl         ObsAuxCtrl_;
  typedef typename MODEL::State                 State_;
  typedef Observations<MODEL>        Observations_;

 public:
// -----------------------------------------------------------------------------
  HofX() {}
// -----------------------------------------------------------------------------
  ~HofX() {}
// -----------------------------------------------------------------------------
  int execute(const util::Config & fullConfig) {
//  Setup observation window
    const util::Config windowConf(fullConfig, "assimilation_window");
    const util::Duration winlen(windowConf.getData("window_length"));
    const util::DateTime winbgn(windowConf.getData("window_begin"));
    const util::DateTime winend(winbgn + winlen);
    LOG(Configs) << "Observation window is:\n" << windowConf;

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

//  Setup forecast outputs
    PostProcessor<State_> post;

    const util::Config prtConfig(fullConfig, "prints", true);
    post.enrollProcessor(new StateInfo<State_>("fc", prtConfig));

//  Setup observations
    const util::Config biasConfig(fullConfig, "ObsBias", true);
    ObsAuxCtrl_ ybias(biasConfig);

//  Setup observations
    unsigned nobs = fullConfig.getElementSize("Observation");
    std::vector<boost::shared_ptr<Observer<MODEL, State_> > > pobs;

    for (unsigned jobs = 0; jobs < nobs; ++jobs) {
      const util::Config obsConfig(fullConfig, "Observation", jobs);
      LOG(Configs) << "Observation configuration is:\n" << obsConfig;
      Observations_ yy(obsConfig, winbgn, winend);

      boost::shared_ptr<Observer<MODEL, State_> >
        pp(new Observer<MODEL, State_>(yy, ybias));
      post.enrollProcessor(pp);
      pobs.push_back(pp);
    }

//  Compute H(x)
    xx.forecast(moderr, winlen, post);
    LOG(Info) << "HofX: Finished observation computation.";
    LOGS(Info, Test) << "Final state:" << xx;

//  Save H(x)
    for (unsigned jobs = 0; jobs < nobs; ++jobs) {
      boost::scoped_ptr<Observations_> yobs(pobs[jobs]->release());
      LOGS(Info, Test) << "H(x):" << *yobs;
      yobs->save("hofx");
    }

    return 0;
  }
// -----------------------------------------------------------------------------
};

}  // namespace oops
#endif  // OOPS_RUNS_HOFX_H_
