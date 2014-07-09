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

#ifndef OOPS_BASE_OBSERVERTL_H_
#define OOPS_BASE_OBSERVERTL_H_

#include <memory>

#include <boost/scoped_ptr.hpp>

#include "oops/base/Departures.h"
#include "oops/base/Observations.h"
#include "oops/base/PostBaseTL.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/asser1.h"

namespace oops {

/// Computes observation equivalent TL and AD to/from increments.

template <typename MODEL, typename INCR> class ObserverTL : public PostBaseTL<INCR> {
  typedef typename MODEL::Locations             ObsLocations_;
  typedef typename MODEL::ModelAtLocations      GOM_;
  typedef typename MODEL::ObsAuxIncrement       ObsAuxIncr_;
  typedef typename MODEL::ObsOperatorLinearizationTrajectory  ObsOpTraj_;
  typedef Departures<MODEL>          Departures_;
  typedef Observations<MODEL>        Observations_;

 public:
  ObserverTL(const Observations_ &, const ObsAuxIncr_ &, const ObsOpTraj_ &,
             const util::Duration &, const bool subwin = false);
  ~ObserverTL() {}

  Departures_ * releaseOutputFromTL() {return ydep_.release();}

 private:
// Methods
  void doInitializeTL(const INCR &, const util::DateTime &, const util::Duration &);
  void doProcessingTL(const INCR &);
  void doFinalizeTL(const INCR &);

// Data
  std::auto_ptr<Departures_> ydep_;
  const ObsAuxIncr_ & ybias_;
  const ObsOpTraj_ & traj_;

  util::DateTime winbgn_;   //!< Begining of assimilation window
  util::DateTime winend_;   //!< End of assimilation window
  util::DateTime bgn_;      //!< Begining of currently active observations
  util::DateTime end_;      //!< End of currently active observations
  util::Duration hslot_;    //!< Half time slot
  const bool subwindows_;

  boost::scoped_ptr<GOM_> gom_;
};

// ====================================================================================

template <typename MODEL, typename INCR>
ObserverTL<MODEL, INCR>::ObserverTL(const Observations_ & yobs, const ObsAuxIncr_ & ybias,
                                    const ObsOpTraj_ & traj, const util::Duration & tslot,
                                    const bool subwin)
  : PostBaseTL<INCR>(yobs.windowStart(), yobs.windowEnd()),
    ydep_(yobs.newDepartures()), ybias_(ybias), traj_(traj),
    winbgn_(yobs.windowStart()), winend_(yobs.windowEnd()),
    bgn_(winbgn_), end_(winend_), hslot_(tslot/2), subwindows_(subwin)
{}
// -----------------------------------------------------------------------------
template <typename MODEL, typename INCR>
void ObserverTL<MODEL, INCR>::doInitializeTL(const INCR & dx,
                 const util::DateTime & end, const util::Duration & tstep) {
  const util::DateTime bgn(dx.validTime());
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
  gom_.reset(ydep_->newGOM(bgn_, end_));
}
// -----------------------------------------------------------------------------
template <typename MODEL, typename INCR>
void ObserverTL<MODEL, INCR>::doProcessingTL(const INCR & dx) {
  util::DateTime t1(dx.validTime()-hslot_);
  util::DateTime t2(dx.validTime()+hslot_);
  if (t1 < bgn_) t1 = bgn_;
  if (t2 > end_) t2 = end_;

// Get locations info for interpolator
  boost::scoped_ptr<ObsLocations_> locs(ydep_->locations(t1, t2));

// Interpolate state variables to obs locations
  if (locs->nobs()>0) dx.interpolateTL(*locs, *gom_);
}
// -----------------------------------------------------------------------------
template <typename MODEL, typename INCR>
void ObserverTL<MODEL, INCR>::doFinalizeTL(const INCR &) {
  ydep_->runObsOperatorTL(*gom_, ybias_, traj_);
  gom_.reset();
}
// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_OBSERVERTL_H_
