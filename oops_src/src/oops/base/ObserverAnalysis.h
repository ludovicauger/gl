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

#ifndef OOPS_BASE_OBSERVERANALYSIS_H_
#define OOPS_BASE_OBSERVERANALYSIS_H_

#include <cmath>

#include "oops/base/PostBase.h"
#include "oops/interface/Increment.h"
#include "oops/interface/Geometry.h"
#include "oops/interface/Variables.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/Logger.h"

namespace oops {

// -----------------------------------------------------------------------------

/// Compute time average of states or increments during model run.
/*!
 *  Derived classes will compute IAU
 */

template<typename MODEL, typename STATE>
class ObserverAnalysis: public PostBase<STATE> {
  typedef Geometry<MODEL> Geometry_;
  typedef Increment<MODEL> Increment_;
  typedef Variables<MODEL> Variables_;

public:
  ObserverAnalysis(const eckit::Configuration &);
  virtual ~ObserverAnalysis() {
  }

private:
  void doInitialize(STATE &, const util::DateTime &, const util::Duration &);
  void doProcessing(STATE &);

  const eckit::LocalConfiguration config_;
};

// =============================================================================

template<typename MODEL, typename STATE>
ObserverAnalysis<MODEL, STATE>::ObserverAnalysis(const eckit::Configuration & config) :
    config_(config), PostBase<STATE>(config) {
}

// -----------------------------------------------------------------------------

template<typename MODEL, typename STATE>
void ObserverAnalysis<MODEL, STATE>::doInitialize(STATE & xx,
    const util::DateTime & end, const util::Duration & tstep) {

  const eckit::LocalConfiguration incrConfig(config_, "increment");
  const Variables_ vars(eckit::LocalConfiguration(config_, "variables"));
  const Geometry_  resol(eckit::LocalConfiguration(config_, "resolution"));
  STATE ana(xx);
  STATE stp(xx);

  // Read increment
  Log::info() << "ObserverAnalysis: Read increment at: " << stp.validTime();

  const eckit::LocalConfiguration stpConfig(incrConfig, "starting_point");
  const eckit::LocalConfiguration anaConfig(incrConfig, "analysis");

  stp.read(stpConfig);
  ana.read(anaConfig);

  Increment_ dx(resol, vars, stp.validTime());
  dx.diff(ana, stp);
  xx += dx;
}

// -----------------------------------------------------------------------------

template<typename MODEL, typename STATE>
void ObserverAnalysis<MODEL, STATE>::doProcessing(STATE & xx) {

}

// -----------------------------------------------------------------------------

}// namespace oops

#endif  // OOPS_BASE_OBSERVERANALYSIS_H_
