/*
 * (C) Copyright 2009-2016 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#ifndef OOPS_ASSIMILATION_INCREMENTALASSIMILATION_H_
#define OOPS_ASSIMILATION_INCREMENTALASSIMILATION_H_

#include <vector>
#include <boost/scoped_ptr.hpp>

#include "eckit/config/Configuration.h"
#include "util/Logger.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/ControlVariable.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/CostJo.h"
#include "oops/assimilation/Minimizer.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/StateInfo.h"
#include "oops/interface/State.h"

#include "oops/assimilation/DualVector.h"
#include "oops/assimilation/HMatrix.h"
#include "oops/base/Departures.h"

namespace oops {

template<typename MODEL>
void IncrementalAssimilation(ControlVariable<MODEL> & xx,
    CostFunction<MODEL> & J, const eckit::Configuration & config) {
  typedef ControlIncrement<MODEL> CtrlInc_;
  typedef Minimizer<MODEL> Minimizer_;
  typedef State<MODEL> State_;
  typedef DualVector<MODEL> Dual_;
  typedef Departures<MODEL> Departures_;
  typedef CostJo<MODEL> CostJo_;

// Setup outer loop
  std::vector < eckit::LocalConfiguration > iterconfs;
  config.get("variational.iteration", iterconfs);
  unsigned int nouter = iterconfs.size();
  Log::info() << "Running incremental assimilation with " << nouter
      << " outer iterations." << std::endl;

// Setup minimizer
  eckit::LocalConfiguration minConf(config, "minimizer");
  const long nnout = nouter;
  minConf.set("nouter", nnout);
  boost::scoped_ptr < Minimizer_ > minim(MinFactory<MODEL>::create(minConf, J));

  for (unsigned jouter = 0; jouter < nouter; ++jouter) {
//  Get configuration for current outer iteration
    Log::info() << "IncrementalAssimilation: Configuration for outer iteration "
        << jouter << ":\n" << iterconfs[jouter];

//  Setup for the trajectory run
    PostProcessor<State_> post;
    if (iterconfs[jouter].has("prints")) {
      const eckit::LocalConfiguration prtConfig(iterconfs[jouter], "prints");
      post.enrollProcessor(new StateInfo<State_>("traj", prtConfig));
    }

//  Setup quadratic problem
    J.linearize(xx, iterconfs[jouter], post);

//  Minimization
    boost::scoped_ptr<CtrlInc_> dx(minim->minimize(iterconfs[jouter]));

//  Compute analysis in physical space
    J.addIncrement(xx, *dx);

//  Reproduce oman in masterodb
    if (config.has("mimic_masterodb_oman")) {
      Log::info() << "IncrementalAssimilation: Write analysis ";
      xx.state().write(eckit::LocalConfiguration(config, "output"));

      Log::info() << "IncrementalAssimilation: Mimic an_depar in var/CNT0";
      Dual_ vv;
      const HMatrix<MODEL> H(J);
      H.multiply(*dx, vv);
      const Departures_ & dy = dynamic_cast<const Departures_ &>(*vv.getv(0));
      Departures_ dy0(dy);

      dy0.read("fg_depar@body");
      dy0 -= dy;
      dy0.save("an_depar@body");

      const CostJo_ & Jo = dynamic_cast<const CostJo_ &>(J.jterm(0));
      boost::scoped_ptr < Departures_ > grad(Jo.multiplyCoInv(dy0));
      double zjo = Jo.printJo(dy0, *grad);
    }

//  Clean-up trajectory, etc...
    J.resetLinearization();
  }
}

} // namespace oops
#endif  // OOPS_ASSIMILATION_INCREMENTALASSIMILATION_H_
