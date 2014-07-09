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

#ifndef OOPS_ASSIMILATION_COSTTERMBASE_H_
#define OOPS_ASSIMILATION_COSTTERMBASE_H_

#include <boost/shared_ptr.hpp>

#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/ControlVariable.h"
#include "oops/base/PostBase.h"
#include "oops/base/PostBaseTL.h"
#include "oops/base/PostBaseAD.h"

namespace util {
  class Config;
}

namespace oops {

// -----------------------------------------------------------------------------

/// Base Class for Cost Function Terms
/*!
 * Abstract base class for the terms of the cost function.
 */

template<typename MODEL> class CostTermBase {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::State                 State_;
  typedef boost::shared_ptr<PostBase<State_> >        PostPtr_;
  typedef boost::shared_ptr<PostBaseTL<Increment_> >  PostTLPtr_;
  typedef boost::shared_ptr<PostBaseAD<Increment_> >  PostADPtr_;

 public:
/// Destructor
  virtual ~CostTermBase() {}

/// Initialize before nonlinear model integration.
  virtual PostPtr_ initialize(const ControlVariable<MODEL> &) const =0;
  virtual PostPtr_ initializeTraj(const ControlVariable<MODEL> &,
                                  const Geometry_ &, const util::Config &) =0;

/// Finalize computation after nonlinear model integration.
  virtual double finalize(const util::Config &) const =0;
  virtual double finalizeTraj(const util::Config &) =0;

/// Initialize before starting the TL run.
  virtual PostTLPtr_ setupTL(const ControlIncrement<MODEL> &) const =0;

/// Initialize before starting the AD run.
  virtual PostADPtr_ setupAD(boost::shared_ptr<const GeneralizedDepartures>,
                             ControlIncrement<MODEL> &) const =0;

/// Multiply by covariance (or weight) matrix and its inverse.
  virtual GeneralizedDepartures * multiplyCovar(const GeneralizedDepartures &) const =0;
  virtual GeneralizedDepartures * multiplyCoInv(const GeneralizedDepartures &) const =0;

/// Provide new dual space vector (for example a Departure for Jo).
  virtual GeneralizedDepartures * newDualVector() const =0;

/// Gradient at first guess.
  virtual GeneralizedDepartures * newGradientFG() const =0;

/// Reset trajectory.
  virtual void resetLinearization() =0;
};

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTTERMBASE_H_
