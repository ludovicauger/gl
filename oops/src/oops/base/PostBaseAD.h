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

#ifndef OOPS_BASE_POSTBASEAD_H_
#define OOPS_BASE_POSTBASEAD_H_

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
 *  PostBaseAD is the base class for all cost function processors, it
 *  is mostly used so that PostProcessorAD can hold a vector of such
 *  processors.
 *  The difference with PostBase is that the adjoint can modify the
 *  increment.
 */

template <typename INCR> class PostBaseAD : private boost::noncopyable {
 public:
  PostBaseAD(const util::DateTime & start, const util::DateTime & finish,
           const util::Duration & freq = util::Duration(0))
    : timer_(start, finish, freq) {}
  virtual ~PostBaseAD() {}

  void initializeAD(const util::DateTime & bgn, const util::DateTime & end,
                    const util::Duration & step) {
    timer_.initialize(bgn, end, step);
    this->doFirstAD(bgn, end, step);
  }

  void processAD(INCR & dx) {
    if (timer_.itIsTime(dx.validTime())) this->doProcessingAD(dx);
  }

  void finalizeAD() {
    this->doLastAD();
  }

 private:
  PostTimer timer_;
  virtual void doFirstAD(const util::DateTime &, const util::DateTime &,
                         const util::Duration &) =0;
  virtual void doProcessingAD(INCR &) =0;
  virtual void doLastAD() =0;
};

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_POSTBASEAD_H_
