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

#ifndef OOPS_BASE_POSTBASETL_H_
#define OOPS_BASE_POSTBASETL_H_

#include <boost/noncopyable.hpp>

#include "oops/base/GeneralizedDepartures.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/PostTimer.h"

namespace oops {

// -----------------------------------------------------------------------------

/// Handles post-processing of model fields related to cost function.
/*!
 *  PostBaseTL is the base class for all cost function processors, it
 *  is mostly used so that PostProcessorTL can hold a vector of such
 *  processors.
 *  By default processing is performed on every call.
 */

template <typename INCR> class PostBaseTL : private boost::noncopyable {
 public:
  PostBaseTL(const util::DateTime & start, const util::DateTime & finish,
             const util::Duration & freq = util::Duration(0))
    : timer_(start, finish, freq) {}
  virtual ~PostBaseTL() {}

  void initializeTL(const util::DateTime & bgn, const util::DateTime & end,
                    const util::Duration & step) {
    timer_.initialize(bgn, end, step);
    this->doInitializeTL(bgn, end, step);
  }

  void processTL(const INCR & dx) {
    if (timer_.itIsTime(dx.validTime())) this->doProcessingTL(dx);
  }

  void finalizeTL() {
    this->doFinalizeTL();
  }

/// Return TL dual space output
  virtual GeneralizedDepartures * releaseOutputFromTL() =0;

 private:
  PostTimer timer_;
  virtual void doInitializeTL(const util::DateTime &, const util::DateTime &,
                         const util::Duration &) =0;
  virtual void doProcessingTL(const INCR &) =0;
  virtual void doFinalizeTL() =0;
};

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_POSTBASETL_H_
