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

#ifndef OOPS_BASE_ENSEMBLE_H_
#define OOPS_BASE_ENSEMBLE_H_

#include <boost/ptr_container/ptr_vector.hpp>
#include <boost/scoped_ptr.hpp>
#include <string>

#include "logger/Logger.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/ControlVariable.h"
#include "oops/base/Geometry.h"
#include "oops/base/Variables.h"
#include "util/abor1_cpp.h"
#include "util/asser1.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/dot_product.h"
#include "util/Duration.h"
#include "util/asser1.h"

namespace oops {

// -----------------------------------------------------------------------------

/// Ensemble

template<typename MODEL> class Ensemble {
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::State                 State_;

 public:
/// Constructor
  Ensemble(const util::DateTime&, const util::Config&);

/// Destructor
  virtual ~Ensemble() {}

  /// Accessors
  unsigned size() const {
    return rank_;
  }
  Increment_ & operator[](const int ii) {
    return ensemblePerturbs_[ii];
  }
  const Increment_ & operator[](const int ii) const {
    return ensemblePerturbs_[ii];
  }

  void linearize(const State_&, const Geometry &);

  Increment_ * newIncrement() const {return new Increment_(*resol_, vars_, validTime_);}

 private:
  const util::Config config_;
  const util::DateTime validTime_;
  boost::scoped_ptr<Geometry> resol_;
  const Variables vars_;
  int rank_;
  boost::ptr_vector<Increment_> ensemblePerturbs_;
};

// ====================================================================================

template<typename MODEL>
Ensemble<MODEL>::Ensemble(const util::DateTime& validTime, const util::Config& conf)
  : config_(conf), validTime_(validTime), resol_(),
    vars_(util::Config(conf, "variables")),
    rank_(conf.getInt("members")),
    ensemblePerturbs_() {
  LOG(Trace) << "Ensemble:contructor done";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void Ensemble<MODEL>::linearize(const State_& xb, const Geometry & resol) {
  ASSERT(xb.validTime() == validTime_);
  State_ xblr(xb, resol);
  resol_.reset(new Geometry(resol));
  Accumulator<Increment_, State_> bgmean(*resol_, vars_, validTime_);
  bgmean.accumul(1.0, xblr);
  const double rr = 1.0/static_cast<double>(rank_);

  unsigned nfiles = config_.getElementSize("state");
  ASSERT(nfiles == rank_);

  State_ xread(xblr);
  for (unsigned jm = 0; jm < rank_; ++jm) {
    util::Config fconf(config_, "state", jm);
    xread.read(fconf);
    ASSERT(xread.validTime() == validTime_);

//  Ensemble will be centered around bg
    Increment_ * dx = new Increment_(*resol_, vars_, validTime_);
    dx->diff(xread, xblr);
    ensemblePerturbs_.push_back(dx);

//  Compute bg - ensemble mean
    bgmean.accumul(-rr, xread);
  }

// Re-center around mean instead of bg and rescale
  const double rk = 1.0 / sqrt((static_cast<double>(rank_) - 1.0));
  for (unsigned jm = 0; jm < rank_; ++jm) {
    ensemblePerturbs_[jm] += bgmean;
    ensemblePerturbs_[jm] *= rk;
  }
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_ENSEMBLE_H_
