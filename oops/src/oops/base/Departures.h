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

#ifndef OOPS_BASE_DEPARTURES_H_
#define OOPS_BASE_DEPARTURES_H_

#include <iostream>
#include <string>

#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>

#include "logger/Logger.h"
#include "oops/base/GeneralizedDepartures.h"
#include "oops/base/ObsErrorBase.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/asser1.h"
#include "util/dot_product.h"

namespace oops {

template<typename MODEL> class Departures;

template<typename MODEL>
std::ostream & operator<< (std::ostream &, const Departures<MODEL> &);

/// Difference between two observation vectors.
/*!
 * A departure is the difference between two observations.
 * The archetypal example is \f$ \mathbf{y} - {\cal H}(\mathbf{x}) \f$.
 *
 * Keeping an observation space vector here is necessary for the implementation
 * of generic observation error covariance matrices.
 */

// -----------------------------------------------------------------------------
template <typename MODEL> class Departures : public GeneralizedDepartures {
  typedef typename MODEL::Locations             ObsLocations_;
  typedef typename MODEL::ModelAtLocations      GOM_;
  typedef typename MODEL::ObsAuxIncrement       ObsAuxIncr_;
  typedef typename MODEL::ObsOperator           ObsOperator_;
  typedef typename MODEL::ObsVector             ObsVector_;
  typedef typename MODEL::ObsOperatorLinearizationTrajectory  ObsOpTraj_;
  typedef ObsErrorBase<MODEL>     ObsErrorBase_;

 public:
// Constructors and destructor
  Departures(boost::shared_ptr<ObsOperator_>, ObsVector_ *,
             const util::DateTime &, const util::DateTime &);
  Departures(const Departures &, const bool copyDep = true);
  ~Departures();

// Linear algebra operators
  Departures & operator=(const Departures &);
  Departures & operator+=(const Departures &);
  Departures & operator-=(const Departures &);
  Departures & operator*=(const double &);
  Departures & operator*=(const Departures &);
  Departures & operator/=(const Departures &);
  void zero();
  void invert();
  void axpy(const double &, const Departures &);
  double dot_product_with(const Departures &) const;

/// Get GOM
  GOM_ * newGOM(const util::DateTime &, const util::DateTime &) const;

/// Get observations locations
  ObsLocations_ * locations(const util::DateTime &, const util::DateTime &) const;

/// Compute observations equivalents (TL)
  void runObsOperatorTL(const GOM_ &, const ObsAuxIncr_ &, const ObsOpTraj_ &);

/// Compute observations equivalents (AD)
  void runObsOperatorAD(GOM_ &, ObsAuxIncr_ &, const ObsOpTraj_ &) const;

/// Add to Observations
  void updateObservations(ObsVector_ & yy) const {yy += *dep_;}

/// Save departures values
  void save(const std::string &) const;

/// Print human readable departures informations
  friend std::ostream & operator<< <> (std::ostream &, const Departures &);
/// Number of obs (for info only)
  unsigned nobs() const {return dep_->nobs();}

/// Start of assimilation window
  const util::DateTime & windowStart() const {return winbgn_;}
/// End of assimilation window
  const util::DateTime & windowEnd() const {return winend_;}

/// Double despatch for obs error covariance methods
  Departures * helpCovarMultiply(const ObsErrorBase_ & R) const {
    return new Departures(oper_, R.mult(*dep_), winbgn_, winend_);
  }
  Departures * helpCovarMultInv(const ObsErrorBase_ & R) const {
    return new Departures(oper_, R.inv_mult(*dep_), winbgn_, winend_);
  }
  void helpCovarRandomize(const ObsErrorBase_ & R) {
    R.randomize(*dep_);
  }

 private:
  boost::shared_ptr<ObsOperator_> oper_;
  boost::scoped_ptr<ObsVector_> dep_;
  const util::DateTime winbgn_;
  const util::DateTime winend_;
};

// =============================================================================

template<typename MODEL>
Departures<MODEL>::Departures(boost::shared_ptr<ObsOperator_> oper, ObsVector_ * val,
                              const util::DateTime & t1, const util::DateTime & t2)
  : oper_(oper), dep_(val), winbgn_(t1), winend_(t2)
{
  LOG(Debug) << "Departures created winbgn=" << winbgn_ << ", winend=" << winend_;
  LOG(Trace) << "Departures created";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
Departures<MODEL>::Departures(const Departures & other, const bool copyDep)
  : oper_(other.oper_), dep_(new ObsVector_(*other.dep_, copyDep)),
    winbgn_(other.winbgn_), winend_(other.winend_)
{
  LOG(Debug) << "Departures copied winbgn=" << winbgn_ << ", winend=" << winend_;
  LOG(Trace) << "Departures copy-created";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
Departures<MODEL>::~Departures() {
  LOG(Trace) << "Departures destructed";
}
// -----------------------------------------------------------------------------
template <typename MODEL>
typename MODEL::ModelAtLocations * Departures<MODEL>::newGOM(
        const util::DateTime & t1, const util::DateTime & t2) const {
  return oper_->newGOM(t1, t2, true);
}
// -----------------------------------------------------------------------------
template <typename MODEL>
typename MODEL::Locations * Departures<MODEL>::locations(
    const util::DateTime & t1, const util::DateTime & t2) const {
  return oper_->locations(t1, t2);
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void Departures<MODEL>::runObsOperatorTL(const GOM_ & gom, const ObsAuxIncr_ & octl,
                                         const ObsOpTraj_ & traj) {
  return oper_->obsEquivTL(gom, *dep_, octl, traj);
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void Departures<MODEL>::runObsOperatorAD(GOM_ & gom, ObsAuxIncr_ & octl,
                                         const ObsOpTraj_ & traj) const {
  return oper_->obsEquivAD(gom, *dep_, octl, traj);
}
// -----------------------------------------------------------------------------
template<typename MODEL>
Departures<MODEL> & Departures<MODEL>::operator=(const Departures & rhs) {
  ASSERT(oper_ == rhs.oper_);
  *dep_ = *rhs.dep_;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
Departures<MODEL> & Departures<MODEL>::operator+=(const Departures & rhs) {
  ASSERT(oper_ == rhs.oper_);
  *dep_ += *rhs.dep_;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
Departures<MODEL> & Departures<MODEL>::operator-=(const Departures & rhs) {
  ASSERT(oper_ == rhs.oper_);
  *dep_ -= *rhs.dep_;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
Departures<MODEL> & Departures<MODEL>::operator*=(const double & zz) {
  *dep_ *= zz;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
Departures<MODEL> & Departures<MODEL>::operator*=(const Departures & rhs) {
  ASSERT(oper_ == rhs.oper_);
  *dep_ *= *rhs.dep_;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
Departures<MODEL> & Departures<MODEL>::operator/=(const Departures & rhs) {
  ASSERT(oper_ == rhs.oper_);
  *dep_ /= *rhs.dep_;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void Departures<MODEL>::zero() {
  dep_->zero();
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void Departures<MODEL>::invert() {
  dep_->invert();
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void Departures<MODEL>::axpy(const double & zz, const Departures & rhs) {
  ASSERT(oper_ == rhs.oper_);
  dep_->axpy(zz, *rhs.dep_);
}
// -----------------------------------------------------------------------------
template<typename MODEL>
double Departures<MODEL>::dot_product_with(const Departures & other) const {
  ASSERT(oper_ == other.oper_);
  double zz = dot_product(*dep_, *other.dep_);
  return zz;
}
// -----------------------------------------------------------------------------
template <typename MODEL>
void Departures<MODEL>::save(const std::string & name) const {
  oper_->save(name, *dep_);
}
// -----------------------------------------------------------------------------
template <typename MODEL>
std::ostream & operator<<(std::ostream & outs, const Departures<MODEL> & dy) {
  double zavg, zmin, zmax;
  dy.dep_->minMaxAvg(zmin, zmax, zavg);
  outs << std::endl << dy.oper_->obsname() << " nobs= " << dy.dep_->nobs()
       << " Min=" << zmin << ", Max=" << zmax << ", Average=" << zavg;
  return outs;
}
// -----------------------------------------------------------------------------
}  // namespace oops

#endif  // OOPS_BASE_DEPARTURES_H_
