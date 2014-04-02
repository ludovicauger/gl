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

#ifndef OOPS_ASSIMILATION_COSTJB_H_
#define OOPS_ASSIMILATION_COSTJB_H_

#include <boost/scoped_ptr.hpp>
#include <string>

#include "logger/Logger.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/ControlVariable.h"
#include "oops/assimilation/CostJbBase.h"
#include "oops/base/Geometry.h"
#include "oops/base/ModelSpaceCovarianceBase.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/abor1_cpp.h"
#include "util/asser1.h"
#include "util/dot_product.h"

namespace oops {

// -----------------------------------------------------------------------------

/// Jb Cost Function
/*!
 * The CostJb encapsulates the Jb term of the cost function.
 *
 * This class is not really necessary since it is only a special
 * case of the more general CostJbJq weak constraint term
 * with one sub-window. It is provided for readability.
 */

template<typename MODEL> class CostJb : public CostJbBase<MODEL> {
  typedef ControlVariable<MODEL>     CtrlVar_;
  typedef ControlIncrement<MODEL>    CtrlInc_;

 public:
/// Construct \f$ J_b\f$.
  CostJb(const util::Config &, const Geometry &, const util::Duration &);

/// Destructor
  virtual ~CostJb() {}

/// Compute nonlinear \f$ J_b\f$ value.
  double evaluate(const CtrlVar_ &, const CtrlVar_ &);

/// Linearize before the linear computations.
  void linearize(const CtrlVar_ &, const Geometry &);

/// Finalize \f$ J_b\f$ after the TL run.
  CtrlInc_ * evaluateTL(const CtrlInc_ &, const CtrlInc_ &) const;

/// Initialize \f$ J_b\f$ before the AD run.
  CtrlInc_ * evaluateAD(const CtrlInc_ &) const;

/// Multiply by \f$ B\f$ and \f$ B^{-1}\f$.
  void Bmult(const CtrlInc_ &, CtrlInc_ &) const;
  void Bminv(const CtrlInc_ &, CtrlInc_ &) const;

/// Create new increment (set to 0).
  CtrlInc_ * newIncrement() const;

/// Return Jb gradient at first guess.
  const CtrlInc_ & getGradientFG() const {return *gradFG_;}

/// Return first guess \f$ x_0-x_b\f$.
  const CtrlInc_ & getFirstGuess() const {return *dxFG_;}

/// Update gradient without using \f$ B^{-1}\f$.
  void updateGradient(const CtrlInc_ &, const bool add = true) const;

 private:
  boost::scoped_ptr< ModelSpaceCovarianceBase<MODEL> > B_;

/// First guess increment \f$x_0-x_b\f$ or more generally \f$ x_i-M(x_{i-1})\f$.
  boost::scoped_ptr<CtrlInc_> dxFG_;

/// Gradient at first guess \f$ B^{-1}dxFG_ = B^{-1}(x_i-M(x_{i-1}))\f$.
  boost::scoped_ptr<CtrlInc_> gradFG_;

  const util::Duration winLength_;
};

// =============================================================================

//  Jb Term of Cost Function
// -----------------------------------------------------------------------------

template<typename MODEL>
CostJb<MODEL>::CostJb(const util::Config & config, const Geometry & resol,
                      const util::Duration & len)
  : CostJbBase<MODEL>(util::Config(config, "Background"), resol),
    B_(CovarianceFactory<MODEL>::create(util::Config(config, "Covariance"), resol)),
    dxFG_(0), gradFG_(0), winLength_(len)
{
  LOG(Trace) << "CostJb constructed.";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
double CostJb<MODEL>::evaluate(const CtrlVar_ & fg, const CtrlVar_ &) {
// dxFG_ is  x_0 - x_b
  LOG(Trace) << "CostJb:finalize: constructing FG-BG";
  dxFG_.reset(this->newIncrement());
  dxFG_->diff(fg, this->getBackground());
  LOG(Info) << "CostJb: FG-BG" << *dxFG_;

// gradFG_ is B^{-1} ( x_0 - x_b ) as estimated by the minimizer
  if (gradFG_ == 0) {
    gradFG_.reset(this->newIncrement());
    gradFG_->zero();
  }

  const double zjb = 0.5 * dot_product(*dxFG_, *gradFG_);
  LOGS(Info, Test) << "CostJb   : Nonlinear Jb = " << zjb;
  return zjb;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb<MODEL>::linearize(const CtrlVar_ & fg, const Geometry & resol) {
  ASSERT(fg.nsubwin() == 1);
  B_->linearize(fg[0], resol);
}

// -----------------------------------------------------------------------------

template<typename MODEL>
ControlIncrement<MODEL> * CostJb<MODEL>::evaluateTL(const CtrlInc_ &,
                                                    const CtrlInc_ & bgns) const {
  CtrlInc_ * dx = new CtrlInc_(bgns);
  return dx;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
ControlIncrement<MODEL> * CostJb<MODEL>::evaluateAD(const CtrlInc_ &) const {
  CtrlInc_ * ends = this->newIncrement();
  ends->zeroAD();
  return ends;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb<MODEL>::updateGradient(const CtrlInc_ & di, const bool add) const {
  ASSERT(add == true);
  *gradFG_ += di;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb<MODEL>::Bmult(const CtrlInc_ & dxin, CtrlInc_ & dxout) const {
  B_->mult(dxin[0], dxout[0]);
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb<MODEL>::Bminv(const CtrlInc_ & dxin, CtrlInc_ & dxout) const {
  LOG(Warning) << "*** B inverse might not always exist ***";
  B_->inv_mult(dxin[0], dxout[0]);
  LOG(Warning) << "*** B inverse might not always exist ***";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
ControlIncrement<MODEL> * CostJb<MODEL>::newIncrement() const {
  typedef typename MODEL::Increment             Increment_;

  boost::ptr_vector<Increment_> incr4d;
  incr4d.push_back(B_->newIncrement());

  CtrlInc_ * dx = new CtrlInc_(incr4d, winLength_);
  return dx;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTJB_H_
