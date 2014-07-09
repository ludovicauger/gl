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

#ifndef OOPS_BASE_WEIGHTEDDIFFTL_H_
#define OOPS_BASE_WEIGHTEDDIFFTL_H_

#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>
#include <cmath>
#include <map>

#include "oops/base/Accumulator.h"
#include "oops/base/DolphChebyshev.h"
#include "oops/base/PostBaseTL.h"
#include "oops/base/Variables.h"
#include "oops/base/WeightingFct.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/asser1.h"

namespace oops {

// -----------------------------------------------------------------------------

/// Compute time average of states or increments during linear model run.
/*!
 *  Derived classes will compute different types of averages (plain
 *  mean, various types of digital filters) by overwriting the weights
 *  computation method.
 *
 *  A lot of code here is common with WeightedDiff and even WeightedMean,
 *  the design could be improved to reduce code duplication. YT
 */

template <typename MODEL, typename INCR>
class WeightedDiffTL : public PostBaseTL<INCR> {
  typedef typename MODEL::Geometry              Geometry_;
 public:
  WeightedDiffTL(const util::DateTime &, const util::Duration &,
                 const Geometry_ &, const util::Config &,
                 const util::Duration &, WeightingFct &);

  virtual ~WeightedDiffTL() {}

  INCR * releaseOutputFromTL();

 private:

  void doInitializeTL(const INCR &, const util::DateTime &, const util::Duration &);
  void doProcessingTL(const INCR &);
  void doFinalizeTL(const INCR &) {}

  WeightingFct & wfct_;
  std::map< util::DateTime, double > weights_;
  Accumulator<MODEL, INCR, INCR> * avg_;  // Should be unique_ptr
  double sum_;
  bool linit_;
  const util::DateTime vtime_;
  const util::DateTime bgn_;
  const util::DateTime end_;
  util::Duration tstep_;
  util::DateTime bgnleg_;
  util::DateTime endleg_;
};

// =============================================================================

template <typename MODEL, typename INCR>
WeightedDiffTL<MODEL, INCR>::WeightedDiffTL(const util::DateTime & vt,
                                            const util::Duration & span,
                                            const Geometry_ & resol,
                                            const util::Config & config,
                                            const util::Duration & tstep,
                                            WeightingFct & wfct)
  : PostBaseTL<INCR>(vt-span/2, vt+span/2),
    wfct_(wfct), weights_(), avg_(0), sum_(0.0), linit_(false),
    vtime_(vt), bgn_(vt-span/2), end_(vt+span/2), tstep_(tstep),
    bgnleg_(), endleg_()
{
  Variables vars(config);
  avg_ = new Accumulator<MODEL, INCR, INCR>(resol, vars, vtime_);
}

// -----------------------------------------------------------------------------

template <typename MODEL, typename INCR>
INCR * WeightedDiffTL<MODEL, INCR>::releaseOutputFromTL() {
  ASSERT(linit_);
  ASSERT(std::abs(sum_) < 1.0e-8);
  return avg_;
}

// -----------------------------------------------------------------------------

template <typename MODEL, typename INCR>
void WeightedDiffTL<MODEL, INCR>::doInitializeTL(const INCR & dx,
                                                 const util::DateTime & end,
                                                 const util::Duration & tstep) {
  const util::DateTime bgn(dx.validTime());
  ASSERT(bgn <= end);
  if (!linit_ && bgn <= end_ && end >= bgn_) {
    if (tstep_ == util::Duration(0)) tstep_ = tstep;
    ASSERT(tstep_ > util::Duration(0));
    weights_ = wfct_.setWeights(bgn_, end_, tstep_);
    linit_ = true;
    ASSERT(weights_.find(vtime_) != weights_.end());
    weights_[vtime_] -= 1.0;
  }
  bgnleg_ = bgn;
  endleg_ = end;
}

// -----------------------------------------------------------------------------

template <typename MODEL, typename INCR>
void WeightedDiffTL<MODEL, INCR>::doProcessingTL(const INCR & xx) {
  const util::DateTime now(xx.validTime());
  if (((bgnleg_ < end_ && endleg_ > bgn_) || bgnleg_ == endleg_) &&
      (now != endleg_ || now == end_ || now == bgnleg_)) {
    ASSERT(weights_.find(now) != weights_.end());
    const double zz = weights_[now];
    avg_->axpy(zz, xx, false);
    sum_ += zz;
  }
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_WEIGHTEDDIFFTL_H_
