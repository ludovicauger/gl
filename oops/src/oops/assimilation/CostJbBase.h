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

#ifndef OOPS_ASSIMILATION_COSTJBBASE_H_
#define OOPS_ASSIMILATION_COSTJBBASE_H_

#include <boost/noncopyable.hpp>

#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/ControlVariable.h"

namespace util {
  class Config;
}

namespace oops {
  class Geometry;

// -----------------------------------------------------------------------------

/// Jb Cost Function Base Class
/*!
 * The CostJbBase is the base class for Jb terms of the cost function.
 */

template<typename MODEL> class CostJbBase : private boost::noncopyable {
  typedef ControlVariable<MODEL>     CtrlVar_;
  typedef ControlIncrement<MODEL>    CtrlInc_;

 public:
/// Constructor
  CostJbBase(const util::Config &, const Geometry &);

/// Destructor
  virtual ~CostJbBase() {}

/// Compute nonlinear \f$ J_b\f$ value.
  virtual double evaluate(const CtrlVar_ &, const CtrlVar_ &) =0;

/// Linearize before the linear computations.
  virtual void linearize(const CtrlVar_ &, const Geometry &) =0;

/// Finalize \f$ J_b\f$ after the TL run.
  virtual CtrlInc_ * evaluateTL(const CtrlInc_ &, const CtrlInc_ &) const =0;

/// Initialize \f$ J_b\f$ before the AD run.
  virtual CtrlInc_ * evaluateAD(const CtrlInc_ &) const =0;

/// Multiply by \f$ B\f$ and \f$ B^{-1}\f$.
  virtual void Bmult(const CtrlInc_ &, CtrlInc_ &) const =0;
  virtual void Bminv(const CtrlInc_ &, CtrlInc_ &) const =0;

/// Create new increment (set to 0).
  virtual CtrlInc_ * newIncrement() const =0;

/// Return Jb gradient at first guess.
  virtual const CtrlInc_ & getGradientFG() const =0;

/// Return first guess \f$ x_0-x_b\f$.
  virtual const CtrlInc_ & getFirstGuess() const =0;

/// Update gradient without using \f$ B^{-1}\f$.
  virtual void updateGradient(const CtrlInc_ &, const bool add = true) const =0;

/// Return background.
  const CtrlVar_ & getBackground() const {return xb_;}

 private:
  const CtrlVar_ xb_;
};

// -----------------------------------------------------------------------------

template<typename MODEL>
CostJbBase<MODEL>::CostJbBase(const util::Config & config, const Geometry & resol)
  : xb_(config, resol)
{
  LOG(Trace) << "CostJbBase:contructor done";
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTJBBASE_H_
