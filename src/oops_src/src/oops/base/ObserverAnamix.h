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

#ifndef OOPS_BASE_OBSERVERANAMIX_H_
#define OOPS_BASE_OBSERVERANAMIX_H_

#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>
#include <boost/unordered_map.hpp>
#include <cmath>
#include <map>
#include <vector>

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
 *  Derived classes will compute anamix
 */

template<typename MODEL, typename STATE>
class ObserverAnamix: public PostBase<STATE> {

public:
  ObserverAnamix(const eckit::Configuration &);
  virtual ~ObserverAnamix() {
  }

private:
  void doInitialize(STATE &, const util::DateTime &, const util::Duration &);
  void doProcessing(STATE &);

  const eckit::LocalConfiguration config_;
};

// =============================================================================

template<typename MODEL, typename STATE>
ObserverAnamix<MODEL, STATE>::ObserverAnamix(const eckit::Configuration & config) :
    config_(config), PostBase<STATE>(config) {
}

// -----------------------------------------------------------------------------

template<typename MODEL, typename STATE>
void ObserverAnamix<MODEL, STATE>::doInitialize(STATE & xx,
    const util::DateTime & end, const util::Duration & tstep) {
}

// -----------------------------------------------------------------------------

template<typename MODEL, typename STATE>
void ObserverAnamix<MODEL, STATE>::doProcessing(STATE & xx) {
  Log::info() << "ObserverAnamix: Process Anamix at: " << xx.validTime();
  xx.read(config_);
}

// -----------------------------------------------------------------------------

}// namespace oops

#endif  // OOPS_BASE_OBSERVERANAMIX_H_
