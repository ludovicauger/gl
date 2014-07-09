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

#ifndef OOPS_ASSIMILATION_INCREMENTALASSIMILATION_H_
#define OOPS_ASSIMILATION_INCREMENTALASSIMILATION_H_

#include <boost/scoped_ptr.hpp>

#include "logger/Logger.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/ControlVariable.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/Minimizer.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/StateInfo.h"
#include "util/Config.h"

namespace oops {

template<typename MODEL>
void IncrementalAssimilation(ControlVariable<MODEL> & xx, CostFunction<MODEL> & J,
                             const util::Config & config) {
  typedef typename MODEL::State                 State_;
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef Minimizer<MODEL>           Minimizer_;

// Setup outer loop
  const util::Config varConfig(config, "variational");
  const int nouter = varConfig.getElementSize("iteration");
  LOG(Info) << "Running incremental assimilation with " << nouter << " outer iterations.";

// Setup minimizer
  util::Config minConf(config, "minimizer");
  minConf.addElement(".", "nouter");
  minConf.setElement("nouter", nouter);
  boost::scoped_ptr<Minimizer_> minim(MinFactory<MODEL>::create(minConf, J));

  for (unsigned jouter = 0; jouter < nouter; ++jouter) {
//  Get configuration for current outer iteration
    const util::Config iterConfig(varConfig, "iteration", jouter);
    LOG(Info) << "IncrementalAssimilation: Configuration for outer iteration "
              << jouter << ":\n" << iterConfig;

//  Setup for the trajectory run
    PostProcessor<State_> post;
    if (iterConfig.elementExists("prints")) {
      const util::Config prtConfig(iterConfig, "prints");
      post.enrollProcessor(new StateInfo<State_>("traj", prtConfig));
    }

//  Setup quadratic problem
    J.linearize(xx, iterConfig, post);

//  Minimization
    boost::scoped_ptr<CtrlInc_> dx(minim->minimize(iterConfig));

//  Compute analysis in physical space
    J.addIncrement(xx, *dx);

//  Clean-up trajectory, etc...
    J.resetLinearization();
  }
}

}  // namespace oops
#endif  // OOPS_ASSIMILATION_INCREMENTALASSIMILATION_H_
