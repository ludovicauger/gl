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

#ifndef OOPS_BASE_WEIGHTEDDIFFAD_H_
#define OOPS_BASE_WEIGHTEDDIFFAD_H_

#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>
#include <cmath>
#include <map>

#include "oops/base/PostBaseAD.h"
#include "oops/base/Geometry.h"
#include "oops/base/Variables.h"
#include "util/Accumulator.h"
#include "util/DateTime.h"
#include "util/DolphChebyshev.h"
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

template <typename INCR>
class WeightedDiffAD : public PostBaseAD<INCR> {
 public:
  WeightedDiffAD(const util::DateTime &, const util::Duration &,
                   const Geometry &, const util::Config &,
                   const util::Duration &, WeightingFct &);

  virtual ~WeightedDiffAD() {}

  void setupAD(boost::shared_ptr<const INCR>);

 private:

  void doFirstAD(const util::DateTime &, const util::DateTime &,
                 const util::Duration &);
  void doProcessingAD(INCR &);
  void doLastAD() {}

  WeightingFct & wfct_;
  std::map< util::DateTime, double > weights_;
  Accumulator<INCR, INCR> * avg_;
  boost::shared_ptr<const INCR> forcing_;
  double sum_;
  bool linit_;
  const util::DateTime vtime_;
  const util::DateTime bgn_;
  const util::DateTime end_;
  util::Duration tstep_;
  util::DateTime bgnleg_;
  util::DateTime endleg_;
  Variables vars_;
  Geometry resol_;
};

// =============================================================================

template <typename INCR>
WeightedDiffAD<INCR>::WeightedDiffAD(const util::DateTime & vt,
                                     const util::Duration & span,
                                     const Geometry & resol,
                                     const util::Config & config,
                                     const util::Duration & tstep,
                                     WeightingFct & wfct)
  : PostBaseAD<INCR>(vt-span/2, vt+span/2),
    wfct_(wfct), weights_(), avg_(0), forcing_(), sum_(0.0), linit_(false),
    vtime_(vt), bgn_(vt-span/2), end_(vt+span/2), tstep_(tstep),
    bgnleg_(), endleg_(), vars_(config), resol_(resol)
{}

// -----------------------------------------------------------------------------

template <typename INCR>
void WeightedDiffAD<INCR>::setupAD(boost::shared_ptr<const INCR> forcing) {
  forcing_ = forcing;
}

// -----------------------------------------------------------------------------

template <typename INCR>
void WeightedDiffAD<INCR>::doFirstAD(const util::DateTime & bgn,
                                     const util::DateTime & end,
                                     const util::Duration & tstep) {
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

template <typename INCR>
void WeightedDiffAD<INCR>::doProcessingAD(INCR & xx) {
  const util::DateTime now(xx.validTime());
  if (((bgnleg_ < end_ && endleg_ > bgn_) || bgnleg_ == endleg_) &&
      (now != endleg_ || now == end_ || now == bgnleg_)) {
    ASSERT(weights_.find(now) != weights_.end());
    const double zz = weights_[now];
    xx.axpy(zz, *forcing_, false);
    sum_ += zz;
  }
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_WEIGHTEDDIFFAD_H_
