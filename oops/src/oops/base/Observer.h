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

#ifndef OOPS_BASE_OBSERVER_H_
#define OOPS_BASE_OBSERVER_H_

#include <memory>

#include <boost/scoped_ptr.hpp>

#include "oops/base/PostBase.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/asser1.h"

namespace oops {

/// Computes observation equivalent during model run.

// Sub-windows knowledge could be removed if vector of obs was used in
// weak constraint 4D-Var. YT

template <typename MODEL, typename STATE> class Observer : public PostBase<STATE> {
  typedef typename MODEL::Locations             ObsLocations_;
  typedef typename MODEL::ModelAtLocations      GOM_;
  typedef typename MODEL::ObsAuxControl         ObsAuxCtrl_;
  typedef typename MODEL::ObsOperatorLinearizationTrajectory  ObsOpTraj_;
  typedef Observations<MODEL>                   Observations_;

 public:
  Observer(const Observations_ &, const ObsAuxCtrl_ &,
           const util::Duration & tslot = util::Duration(0),
           const bool ltraj = false, const bool subwin = false);
  ~Observer() {}

  Observations_ * release() {return yobs_.release();}
  ObsOpTraj_ * releaseTrajectory();

 private:
// Methods
  void doInitialize(const STATE &, const util::DateTime &, const util::Duration &);
  void doProcessing(const STATE &);
  void doFinalize(const STATE &);

// Data
  std::auto_ptr<Observations_> yobs_;
  const ObsAuxCtrl_ & ybias_;
  std::auto_ptr<ObsOpTraj_> traj_;
  bool ltraj_;

  util::DateTime winbgn_;   //!< Begining of assimilation window
  util::DateTime winend_;   //!< End of assimilation window
  util::DateTime bgn_;      //!< Begining of currently active observations
  util::DateTime end_;      //!< End of currently active observations
  util::Duration hslot_;    //!< Half time slot
  const bool subwindows_;

  boost::scoped_ptr<GOM_> gom_;
};

// ====================================================================================

template <typename MODEL, typename STATE>
Observer<MODEL, STATE>::Observer(const Observations_ & yobs, const ObsAuxCtrl_ & ybias,
                                 const util::Duration & tslot, const bool ltraj,
                                 const bool swin)
  : PostBase<STATE>(),
    yobs_(new Observations_(yobs, false)), ybias_(ybias), traj_(), ltraj_(ltraj),
    winbgn_(yobs.windowStart()), winend_(yobs.windowEnd()),
    bgn_(winbgn_), end_(winend_), hslot_(tslot/2), subwindows_(swin),
    gom_()
{
  if (ltraj_) {
    traj_.reset(yobs_->newObsTraj());
  }
}
// -----------------------------------------------------------------------------
template <typename MODEL, typename STATE>
void Observer<MODEL, STATE>::doInitialize(const STATE & xx,
              const util::DateTime & end, const util::Duration & tstep) {
  const util::DateTime bgn(xx.validTime());
  if (hslot_ == util::Duration(0)) hslot_ = tstep/2;
  if (subwindows_) {
    if (bgn == end) {
      bgn_ = bgn - hslot_;
      end_ = end + hslot_;
    } else {
      bgn_ = bgn;
      end_ = end;
    }
  }
  if (bgn_ < winbgn_) bgn_ = winbgn_;
  if (end_ > winend_) end_ = winend_;
  gom_.reset(yobs_->newGOM(bgn_, end_));
}
// -----------------------------------------------------------------------------
template <typename MODEL, typename STATE>
void Observer<MODEL, STATE>::doProcessing(const STATE & xx) {
  util::DateTime t1(xx.validTime()-hslot_);
  util::DateTime t2(xx.validTime()+hslot_);
  if (t1 < bgn_) t1 = bgn_;
  if (t2 > end_) t2 = end_;

// Get locations info for interpolator
  boost::scoped_ptr<ObsLocations_> locs(yobs_->locations(t1, t2));

// Interpolate state variables to obs locations
  if (locs->nobs()>0) xx.interpolate(*locs, *gom_);
}
// -----------------------------------------------------------------------------
template <typename MODEL, typename STATE>
void Observer<MODEL, STATE>::doFinalize(const STATE &) {
  if (ltraj_) {
    yobs_->runObsOperator(*gom_, ybias_, *traj_);
  } else {
    yobs_->runObsOperator(*gom_, ybias_);
  }
  gom_.reset();
}
// -----------------------------------------------------------------------------
template <typename MODEL, typename STATE>
typename MODEL::ObsOperatorLinearizationTrajectory *
Observer<MODEL, STATE>::releaseTrajectory() {
  ASSERT(ltraj_);
  ltraj_ = false;
  return traj_.release();
}
// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_OBSERVER_H_
