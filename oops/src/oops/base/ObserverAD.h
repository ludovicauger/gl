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

#ifndef OOPS_BASE_OBSERVERAD_H_
#define OOPS_BASE_OBSERVERAD_H_

#include <memory>

#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>

#include "oops/base/PostBaseAD.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/asser1.h"

namespace oops {

/// Computes observation equivalent AD and AD to/from increments.

template <typename MODEL, typename INCR> class ObserverAD : public PostBaseAD<INCR> {
  typedef typename MODEL::Locations             ObsLocations_;
  typedef typename MODEL::ModelAtLocations      GOM_;
  typedef typename MODEL::ObsAuxIncrement       ObsAuxIncr_;
  typedef typename MODEL::ObsOperatorLinearizationTrajectory  ObsOpTraj_;
  typedef Departures<MODEL>                     Departures_;

 public:
  ObserverAD(boost::shared_ptr<const Departures_>, ObsAuxIncr_ *,
             const ObsOpTraj_ &, const util::Duration &, const bool subwin = false);
  ~ObserverAD() {}

  ObsAuxIncr_ * releaseAD() {return ybias_.release();}

 private:
// Methods
  void doFirstAD(const util::DateTime &, const util::DateTime &,
                 const util::Duration &);
  void doProcessingAD(INCR &);
  void doLastAD();


// Data
  boost::shared_ptr<const Departures_> ydep_;
  std::auto_ptr<ObsAuxIncr_> ybias_;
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
ObserverAD<MODEL, INCR>::ObserverAD(boost::shared_ptr<const Departures_> ydep,
                                    ObsAuxIncr_ * ybias,
                                    const ObsOpTraj_ & traj, const util::Duration & tslot,
                                    const bool subwin)
  : PostBaseAD<INCR>(ydep->windowStart(), ydep->windowEnd()),
    ydep_(ydep), ybias_(ybias), traj_(traj),
    winbgn_(ydep->windowStart()), winend_(ydep->windowEnd()),
    bgn_(winbgn_), end_(winend_), hslot_(tslot/2), subwindows_(subwin)
{}
// -----------------------------------------------------------------------------
template <typename MODEL, typename INCR>
void ObserverAD<MODEL, INCR>::doFirstAD(const util::DateTime & bgn,
            const util::DateTime & end, const util::Duration & tstep) {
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
  ydep_->runObsOperatorAD(*gom_, *ybias_, traj_);
}
// -----------------------------------------------------------------------------
template <typename MODEL, typename INCR>
void ObserverAD<MODEL, INCR>::doProcessingAD(INCR & dx) {
  util::DateTime t1(dx.validTime()-hslot_);
  util::DateTime t2(dx.validTime()+hslot_);
  if (t1 < bgn_) t1 = bgn_;
  if (t2 > end_) t2 = end_;

// Get locations info for interpolator
  boost::scoped_ptr<ObsLocations_> locs(ydep_->locations(t1, t2));

// Interpolate state variables to obs locations
  if (locs->nobs()>0) dx.interpolateAD(*locs, *gom_);
}
// -----------------------------------------------------------------------------
template <typename MODEL, typename INCR>
void ObserverAD<MODEL, INCR>::doLastAD() {
  gom_.reset();
}
// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_OBSERVERAD_H_
