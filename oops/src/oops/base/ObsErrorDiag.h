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

#ifndef OOPS_BASE_OBSERRORDIAG_H_
#define OOPS_BASE_OBSERRORDIAG_H_

#include <sstream>
#include <string>

#include <boost/scoped_ptr.hpp>

#include "logger/Logger.h"
#include "oops/base/ObsErrorBase.h"

namespace util {
  class Config;
}

namespace oops {

// -----------------------------------------------------------------------------
/// Diagonal observation error covariance matrix.

template<typename MODEL>
class ObsErrorDiag :public ObsErrorBase<MODEL> {
  typedef typename MODEL::ObsOperator           ObsOperator_;
  typedef typename MODEL::ObsVector             ObsVector_;

 public:
  ObsErrorDiag(const ObsOperator_ &, const util::Config &);
  ~ObsErrorDiag();

/// Linearize and reset for inner loop (nothing in this simple case)
  void linearize(const ObsVector_ &) {}

/// Multiply a Departure by \f$R\f$
  ObsVector_ * mult(const ObsVector_ &) const;

/// Multiply a Departure by \f$R^{-1}\f$
  ObsVector_ * inv_mult(const ObsVector_ &) const;

/// Get mean error for Jo table
  double getMeanError() const;

/// Generate random perturbation
  void randomize(ObsVector_ &) const;

 private:
  boost::scoped_ptr<ObsVector_> stddev_;
  boost::scoped_ptr<ObsVector_> inverseVariance_;
};

// =============================================================================

template<typename MODEL>
ObsErrorDiag<MODEL>::ObsErrorDiag(const ObsOperator_ & oper, const util::Config & config)
  : stddev_(), inverseVariance_()
{
  const std::string col = config.getData("obserror");
  stddev_.reset(oper.read(col));

  inverseVariance_.reset(new ObsVector_(*stddev_));
  *inverseVariance_ *= *inverseVariance_;
  inverseVariance_->invert();

  LOG(Trace) << "ObsErrorDiag:ObsErrorDiag constructed";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
ObsErrorDiag<MODEL>::~ObsErrorDiag() {
  LOG(Trace) << "ObsErrorDiag:~ObsErrorDiag destructed";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
typename MODEL::ObsVector * ObsErrorDiag<MODEL>::mult(const ObsVector_ & dy) const {
  ObsVector_ * res = new ObsVector_(dy);
  *res /= *inverseVariance_;
  return res;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
typename MODEL::ObsVector * ObsErrorDiag<MODEL>::inv_mult(const ObsVector_ & dy) const {
  ObsVector_ * res = new ObsVector_(dy);
  *res *= *inverseVariance_;
  return res;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
double ObsErrorDiag<MODEL>::getMeanError() const {
  double zavg, zmin, zmax;
  stddev_->minMaxAvg(zmin, zmax, zavg);
  return zavg;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void ObsErrorDiag<MODEL>::randomize(ObsVector_ & dy) const {
  dy.random();
  dy *= *stddev_;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_OBSERRORDIAG_H_
