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

#ifndef OOPS_BASE_OBSERVATIONS_H_
#define OOPS_BASE_OBSERVATIONS_H_

#include <iostream>
#include <string>

#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>

#include "logger/Logger.h"
#include "oops/base/Departures.h"
#include "oops/base/ObsErrorBase.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/asser1.h"

namespace oops {

template<typename MODEL> class Observations;

template<typename MODEL>
std::ostream & operator<< (std::ostream &, const Observations<MODEL> &);

/// Observations Class.
/*!
 *  Contains observed values or their model equivalents and the associated
 *  observation operator.
 */

// -----------------------------------------------------------------------------
template <typename MODEL> class Observations {
  typedef typename MODEL::Locations             ObsLocations_;
  typedef typename MODEL::ModelAtLocations      GOM_;
  typedef typename MODEL::ObsAuxControl         ObsAuxCtrl_;
  typedef typename MODEL::ObsOperator           ObsOperator_;
  typedef typename MODEL::ObsVector             ObsVector_;
  typedef typename MODEL::ObsOperatorLinearizationTrajectory  ObsOpTraj_;
  typedef Departures<MODEL>       Departures_;
  typedef ObsErrorBase<MODEL>     ObsErrorBase_;

 public:
  Observations(const util::Config &, const util::DateTime &, const util::DateTime &);
  Observations(const Observations &, const bool copyObs = true);
  ~Observations();
  Observations & operator=(const Observations &);

/// Interactions with Departures
  Departures_ * newDepartures(const std::string & name = "") const;
  Departures_ operator-(const Observations & other) const;
  Observations & operator+=(const Departures_ &);

/// Get GOM
  GOM_ * newGOM(const util::DateTime &, const util::DateTime &) const;

/// Get observations locations
  ObsLocations_ * locations(const util::DateTime &, const util::DateTime &) const;

/// Get observation operator trajectory
  ObsOpTraj_ * newObsTraj() const;

/// Compute observations equivalents
  void runObsOperator(const GOM_ &, const ObsAuxCtrl_ &);
  void runObsOperator(const GOM_ &, const ObsAuxCtrl_ &, ObsOpTraj_ &);

/// Generate observation distribution
  void generateDistribution(const util::Config &);

/// Save observations values
  void save(const std::string &) const;

/// Print human readable observations informations
  friend std::ostream & operator<< <> (std::ostream &, const Observations &);

/// Start of assimilation window
  const util::DateTime & windowStart() const {return winbgn_;}
/// End of assimilation window
  const util::DateTime & windowEnd() const {return winend_;}

/// Double despatch for obs error covariance methods
  ObsErrorBase_ * helpCovarCreate(const util::Config & conf) const;
  void helpCovarLinearize(ObsErrorBase_ & R) const {R.linearize(*obs_);}

 private:
  boost::shared_ptr<ObsOperator_> oper_;
  boost::scoped_ptr<ObsVector_> obs_;
  const util::DateTime winbgn_;
  const util::DateTime winend_;
};

// =============================================================================

template <typename MODEL>
Observations<MODEL>::Observations(const util::Config & config,
                                  const util::DateTime & t1, const util::DateTime & t2)
  : oper_(), obs_(), winbgn_(t1), winend_(t2)
{
  oper_.reset(ObsOperator_::create(config));
  LOG(Trace) << "Observations:Observations ObsOperator created";

  if (config.elementExists("ObsData/obsvalue")) {
    const std::string name = config.getData("ObsData/obsvalue");
    obs_.reset(oper_->read(name));
    LOG(Trace) << "Observations:Observations ObsVector created";
  }

  LOG(Debug) << "Observations created winbgn=" << winbgn_ << ", winend=" << winend_;
  LOG(Debug) << "Observations created: " << *this;
  LOG(Trace) << "Observations created";
}
// -----------------------------------------------------------------------------
template <typename MODEL>
Observations<MODEL>::Observations(const Observations & other, const bool copyObs)
  : oper_(other.oper_), obs_(new ObsVector_(*other.obs_, copyObs)),
    winbgn_(other.winbgn_), winend_(other.winend_)
{
  LOG(Debug) << "Observations copied winbgn=" << winbgn_ << ", winend=" << winend_;
  LOG(Trace) << "Observations copy-created";
}
// -----------------------------------------------------------------------------
template <typename MODEL>
Observations<MODEL>::~Observations() {
  LOG(Trace) << "Observations destructed";
}
// -----------------------------------------------------------------------------
template <typename MODEL>
Observations<MODEL> & Observations<MODEL>::operator=(const Observations & rhs) {
  ASSERT(oper_ == rhs.oper_);
  *obs_ = *rhs.obs_;
  return *this;
}
// -----------------------------------------------------------------------------
template <typename MODEL>
Departures<MODEL> * Observations<MODEL>::newDepartures(const std::string & name) const {
  ObsVector_ * ovec;
  if (name != "") {
    ovec = oper_->read(name);
  } else {
    ovec = new ObsVector_(*obs_, false);
  }
  return new Departures_(oper_, ovec, winbgn_, winend_);
}
// -----------------------------------------------------------------------------
template <typename MODEL>
Departures<MODEL> Observations<MODEL>::operator-(const Observations & other) const {
  ASSERT(oper_ == other.oper_);
  ObsVector_ * ovec = new ObsVector_(*obs_, true);
  *ovec -= *other.obs_;
  return Departures_(oper_, ovec, winbgn_, winend_);  // RVO should work
}
// -----------------------------------------------------------------------------
template <typename MODEL>
Observations<MODEL> & Observations<MODEL>::operator+=(const Departures_ & dy) {
  dy.updateObservations(*obs_);
  return *this;
}
// -----------------------------------------------------------------------------
template <typename MODEL>
typename MODEL::ModelAtLocations * Observations<MODEL>::newGOM(
          const util::DateTime & t1, const util::DateTime & t2) const {
  return oper_->newGOM(t1, t2, false);
}
// -----------------------------------------------------------------------------
template <typename MODEL>
typename MODEL::Locations * Observations<MODEL>::locations(
      const util::DateTime & t1, const util::DateTime & t2) const {
  return oper_->locations(t1, t2);
}
// -----------------------------------------------------------------------------
template <typename MODEL>
typename MODEL::ObsOperatorLinearizationTrajectory *
  Observations<MODEL>::newObsTraj() const {
  return oper_->newObsTraj();
}
// -----------------------------------------------------------------------------
template <typename MODEL>
void Observations<MODEL>::runObsOperator(const GOM_ & gom, const ObsAuxCtrl_ & ybias) {
  oper_->obsEquiv(gom, *obs_, ybias);
}
// -----------------------------------------------------------------------------
template <typename MODEL>
void Observations<MODEL>::runObsOperator(const GOM_ & gom, const ObsAuxCtrl_ & ybias,
                                         ObsOpTraj_ & traj) {
  oper_->obsEquiv(gom, *obs_, ybias, traj);
}
// -----------------------------------------------------------------------------
template <typename MODEL>
void Observations<MODEL>::generateDistribution(const util::Config & config) {
  const util::Config genConf(config, "Generate");
  obs_.reset(oper_->distribute(genConf, winbgn_, winend_));
}
// -----------------------------------------------------------------------------
template <typename MODEL>
void Observations<MODEL>::save(const std::string & name) const {
  oper_->save(name, *obs_);
}
// -----------------------------------------------------------------------------
template <typename MODEL>
ObsErrorBase<MODEL> * Observations<MODEL>::helpCovarCreate(
                                      const util::Config & config) const {
  return ObsErrorFactory<MODEL>::create(*oper_, config);
}
// -----------------------------------------------------------------------------
template <typename MODEL>
std::ostream & operator<<(std::ostream & outs, const Observations<MODEL> & yy) {
  double zavg, zmin, zmax;
  yy.obs_->minMaxAvg(zmin, zmax, zavg);
  outs << std::endl << yy.oper_->obsname() << " nobs= " << yy.obs_->nobs()
       << " Min=" << zmin << ", Max=" << zmax << ", Average=" << zavg;
  return outs;
}
// -----------------------------------------------------------------------------
}  // namespace oops

#endif  // OOPS_BASE_OBSERVATIONS_H_
