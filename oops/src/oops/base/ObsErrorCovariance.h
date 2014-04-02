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

#ifndef OOPS_BASE_OBSERRORCOVARIANCE_H_
#define OOPS_BASE_OBSERRORCOVARIANCE_H_

#include <string>

#include <boost/noncopyable.hpp>
#include <boost/scoped_ptr.hpp>

#include "oops/base/Departures.h"
#include "oops/base/Observations.h"
#include "oops/base/ObsErrorBase.h"
#include "util/Config.h"

namespace oops {

// -----------------------------------------------------------------------------
/// Observation error covariance matrix
/*!
 *  This class provides the operations associated with the observation
 *  error covariance matrix. It contains a list of observation error
 *  covariances specific for each observation type.
 */

template <typename MODEL>
class ObsErrorCovariance : private boost::noncopyable {
  typedef Departures<MODEL>          Departures_;
  typedef Observations<MODEL>        Observations_;
  typedef ObsErrorBase<MODEL>        ObsErrorBase_;

 public:
  ObsErrorCovariance(const Observations_ &, const util::Config &);
  ~ObsErrorCovariance();

/// Linearize and reset for inner loop if needed
  void linearize(const Observations_ & yy) {
    yy.helpCovarLinearize(*obserr_);
  }

/// Multiply a Departure by \f$R\f$
  Departures_ * mult(const Departures_ & dy) const {
    return dy.helpCovarMultiply(*obserr_);
  }

/// Multiply a Departure by \f$R^{-1}\f$
  Departures_ * inv_mult(const Departures_ & dy) const {
    return dy.helpCovarMultInv(*obserr_);
  }

/// Get mean error for Jo table
  double getMeanError() const {return obserr_->getMeanError();}

/// Generate random perturbation
  void randomize(Departures_ & dy) const {
    return dy.helpCovarRandomize(*obserr_);
  }

 private:
  boost::scoped_ptr<ObsErrorBase_> obserr_;
};

// ====================================================================================

template <typename MODEL>
ObsErrorCovariance<MODEL>::ObsErrorCovariance(const Observations_ & obs,
                                              const util::Config & conf)
  : obserr_(obs.helpCovarCreate(conf))
{
  LOG(Trace) << "ObsErrorCovariance created";
}
// -----------------------------------------------------------------------------
template <typename MODEL>
ObsErrorCovariance<MODEL>::~ObsErrorCovariance() {
  LOG(Trace) << "ObsErrorCovariance destructed";
}
// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_OBSERRORCOVARIANCE_H_
