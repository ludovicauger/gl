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

#ifndef OOPS_RUNS_VARIATIONAL_H_
#define OOPS_RUNS_VARIATIONAL_H_

#include <string>

#include <boost/scoped_ptr.hpp>

#include "logger/Logger.h"
#include "oops/assimilation/ControlVariable.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/IncrementalAssimilation.h"
#include "oops/assimilation/Minimizer.h"
#include "oops/assimilation/instantiateCostFactory.h"
#include "oops/assimilation/instantiateMinFactory.h"
#include "oops/base/Geometry.h"
#include "oops/base/Observations.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/StateInfo.h"
#include "oops/base/StateWriter.h"
#include "oops/base/instantiateCovarFactory.h"
#include "oops/base/instantiateObsErrorFactory.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"

namespace oops {

template <typename MODEL> class Variational {
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::State                 State_;

 public:
// -----------------------------------------------------------------------------
  Variational() {
    instantiateCostFactory<MODEL>();
    instantiateCovarFactory<MODEL>();
    instantiateMinFactory<MODEL>();
    instantiateObsErrorFactory<MODEL>();
  }
// -----------------------------------------------------------------------------
  ~Variational() {}
// -----------------------------------------------------------------------------
  int execute(const util::Config & fullConfig) {
//  Get assimilation window configuration
    const util::Config cfConf(fullConfig, "cost_function");
    const util::Duration winlen(cfConf.getData("window_length"));
    const util::DateTime winbgn(cfConf.getData("window_begin"));
    const util::DateTime winend(winbgn + winlen);

//  Setup resolution
    const util::Config resolConfig(fullConfig, "resolution");
    const Geometry resol(resolConfig);

//  Setup ModelConfig_
    const util::Config modelConfig(fullConfig, "model");
    const ModelConfig_ model(resol, modelConfig);

//  Setup cost function
    boost::scoped_ptr< CostFunction<MODEL> > J(CostFactory<MODEL>::create(cfConf, model));

//  Setup minimizer
    const util::Config minimConf(fullConfig, "minimizer");
    boost::scoped_ptr< Minimizer<MODEL> > minim(MinFactory<MODEL>::create(minimConf));

//  Initialize first guess from background
    ControlVariable<MODEL> xx(J->jb().getBackground());

//  Perform Incremental Variational Assimilation
    IncrementalAssimilation<MODEL>(xx, *J, *minim, fullConfig);

//  Save analysis and final diagnostics
    PostProcessor<State_> post;
    const util::Config outConfig(fullConfig, "output");
    post.enrollProcessor(new StateWriter<State_>(winbgn, outConfig));

    const util::Config finalConfig(fullConfig, "final");
    const util::Config prtConfig(finalConfig, "prints");
    post.enrollProcessor(new StateInfo<State_>("final", prtConfig));

    J->evaluate(xx, finalConfig, post);

    return 0;
  }
// -----------------------------------------------------------------------------
};

}  // namespace oops
#endif  // OOPS_RUNS_VARIATIONAL_H_
