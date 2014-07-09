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

#ifndef OOPS_RUNS_EXTERNALDFI_H_
#define OOPS_RUNS_EXTERNALDFI_H_

#include <string>

#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>

#include "logger/Logger.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/ModelState.h"
#include "oops/base/StateInfo.h"
#include "oops/base/StateWriter.h"
#include "oops/base/WeightedMean.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/abor1_cpp.h"

namespace oops {

template <typename MODEL> class ExternalDFI {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::ModelAuxControl       ModelAuxCtrl_;
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::State                 State_;

 public:
// -----------------------------------------------------------------------------
  ExternalDFI() {}
// -----------------------------------------------------------------------------
  ~ExternalDFI() {}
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

//  Setup post-processing
    PostProcessor<State_> post;

    const util::Config prtConfig(fullConfig, "prints", true);
    post.enrollProcessor(new StateInfo<State_>("fc", prtConfig));

//  Setup DFI
    PostProcessor<State_> pp(post);

    const util::Config dfiConf(fullConfig, "dfi");
    const util::Duration dfispan(dfiConf.getData("filter_span"));
    const util::DateTime dfitime(bgndate+dfispan/2);
    boost::shared_ptr< WeightedMean<MODEL, State_> >
      pdfi(new WeightedMean<MODEL, State_>(dfitime, dfispan, resol, dfiConf));
    pp.enrollProcessor(pdfi);

//  Run DFI forecast
    xx.forecast(moderr, dfispan, pp);

//  Retrieve initialized state
    boost::scoped_ptr<State_> xdfi(pdfi->releaseMean());
    LOGS(Info, Test) << "Filtered state:" << *xdfi;

//  Setup forecast outputs
    const util::Config outConfig(fullConfig, "output");
    post.enrollProcessor(new StateWriter<State_>(bgndate, outConfig));

//  Run forecast from initialized state
    const util::Duration fclen = fclength - dfispan/2;
    if (fclength < util::Duration(0)) ABORT("DFI: fliter span longer than forecast");
    ModelState<MODEL> zz(*xdfi, model);
    zz.forecast(moderr, fclen, post);
    LOGS(Info, Test) << "Final state:" << zz;

    return 0;
  }
// -----------------------------------------------------------------------------
};

}  // namespace oops
#endif  // OOPS_RUNS_EXTERNALDFI_H_
