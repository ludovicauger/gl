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

#ifndef OOPS_ASSIMILATION_COSTJBJQ_H_
#define OOPS_ASSIMILATION_COSTJBJQ_H_

#include <boost/ptr_container/ptr_vector.hpp>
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
#include "util/asser1.h"
#include "util/dot_product.h"

namespace oops {

// -----------------------------------------------------------------------------

/// Jb + Jq Cost Function
/*!
 * CostJbJq encapsulates the generalized Jb term of the cost weak
 * constraint 4D-Var function (ie Jb+Jq).
 */

template<typename MODEL> class CostJbJq : public CostJbBase<MODEL> {
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef ControlVariable<MODEL>     CtrlVar_;

 public:
/// Construct \f$ J_b\f$.
  CostJbJq(const util::Config &, const Geometry &, const util::Duration &);

/// Destructor
  virtual ~CostJbJq() {}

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
  boost::ptr_vector< ModelSpaceCovarianceBase<MODEL> > B_;

/// First guess increment \f$x_0-x_b\f$ or more generally \f$ x_i-M(x_{i-1})\f$.
  boost::scoped_ptr<CtrlInc_> dxFG_;

/// Gradient at first guess \f$ B^{-1}dxFG_ = B^{-1}(x_i-M(x_{i-1}))\f$.
  boost::scoped_ptr<CtrlInc_> gradFG_;

  const util::Duration subwin_;
};

// =============================================================================

//  Generalized Jb Term of Cost Function
// -----------------------------------------------------------------------------

template<typename MODEL>
CostJbJq<MODEL>::CostJbJq(const util::Config & config, const Geometry & resol,
                          const util::Duration & len)
  : CostJbBase<MODEL>(util::Config(config, "Background"), resol),
    B_(0), dxFG_(0), gradFG_(0), subwin_(len)
{
  unsigned nbg = config.getElementSize("Covariance");
  LOG(Debug) << "There are " << nbg << " covariances.";
  ASSERT(this->getBackground().nsubwin() == nbg);

  for (unsigned jsub = 0; jsub < nbg; ++jsub) {
    const util::Config errConfig(config, "Covariance", jsub);
    B_.push_back(CovarianceFactory<MODEL>::create(errConfig, resol));
  }

  LOG(Trace) << "CostJbJq contructed.";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
double CostJbJq<MODEL>::evaluate(const CtrlVar_ & fg, const CtrlVar_ & xx) {
// dxFG_ will contain x_i - M(x_{i-1})
  dxFG_.reset(this->newIncrement());

// Compute x_0 - x_b for Jb
  (*dxFG_)[0].diff(fg[0], this->getBackground()[0]);
  LOG(Info) << "CostJbJq: x_0 - x_b" << (*dxFG_)[0];
// Compute x_i - M(x_{i-1}) for Jq
  for (unsigned jsub = 1; jsub < B_.size(); ++jsub) {
    (*dxFG_)[jsub].diff(fg[jsub], xx[jsub-1]);
    LOG(Info) << "CostJbJq: x_" << jsub << " - M(x_" << jsub-1 << ")" << (*dxFG_)[jsub];
  }

// gradFG_ is D^{-1} ( x_i - M(x_{i-1}) ) as estimated by the minimizer
  if (gradFG_ == 0) {
    gradFG_.reset(this->newIncrement());
    gradFG_->zero();
  }

  const double zjb = 0.5 * dot_product(*dxFG_, *gradFG_);
  LOGS(Info, Test) << "CostJbJq : Nonlinear Jb = " << zjb;
  return zjb;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJbJq<MODEL>::linearize(const CtrlVar_ & fg, const Geometry & resol) {
  for (unsigned jsub = 0; jsub < B_.size(); ++jsub) {
    B_[jsub].linearize(fg[jsub], resol);
  }
}

// -----------------------------------------------------------------------------

template<typename MODEL>
ControlIncrement<MODEL> * CostJbJq<MODEL>::evaluateTL(const CtrlInc_ & ends,
                                                      const CtrlInc_ & bgns) const {
  CtrlInc_ * dx = new CtrlInc_(ends);
  dx->shift_front();
  *dx *= -1.0;
  *dx += bgns;
  return dx;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
ControlIncrement<MODEL> * CostJbJq<MODEL>::evaluateAD(const CtrlInc_ & dx) const {
  CtrlInc_ * ends = new CtrlInc_(dx);
  *ends *= -1.0;
  ends->shift_back();
  return ends;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJbJq<MODEL>::updateGradient(const CtrlInc_ & di, const bool add) const {
  if (add) {
    *gradFG_ += di;
  } else {
    *gradFG_ = di;
  }
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJbJq<MODEL>::Bmult(const CtrlInc_ & dxin, CtrlInc_ & dxout) const {
  for (unsigned jsub = 0; jsub < B_.size(); ++jsub) {
    B_[jsub].mult(dxin[jsub], dxout[jsub]);

    if (jsub == 0) {
      LOG(Debug) << "CostJbJq:mult Jb is " << 0.5 * dot_product(dxin[0], dxout[0]);
    } else {
      LOG(Debug) << "CostJbJq:mult Jq(" << jsub << ") is "
                 << 0.5 * dot_product(dxin[jsub], dxout[jsub]);
    }
  }
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJbJq<MODEL>::Bminv(const CtrlInc_ & dxin, CtrlInc_ & dxout) const {
  LOG(Warning) << "*** B inverse might not always exist ***";
  for (unsigned jsub = 0; jsub < B_.size(); ++jsub) {
    B_[jsub].inv_mult(dxin[jsub], dxout[jsub]);

    if (jsub == 0) {
      LOG(Debug) << "CostJbJq:inv_mult Jb is " << 0.5 * dot_product(dxin[0], dxout[0]);
    } else {
      LOG(Debug) << "CostJbJq:inv_mult Jq(" << jsub << ") is "
                 << 0.5 * dot_product(dxin[jsub], dxout[jsub]);
    }
  }
  LOG(Warning) << "*** B inverse might not always exist ***";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
ControlIncrement<MODEL> * CostJbJq<MODEL>::newIncrement() const {
  typedef typename MODEL::Increment             Increment_;

  boost::ptr_vector<Increment_> incr4d;
  for (unsigned jsub = 0; jsub < B_.size(); ++jsub) {
    incr4d.push_back(B_[jsub].newIncrement());
  }

  CtrlInc_ * dx = new CtrlInc_(incr4d, subwin_);
  return dx;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTJBJQ_H_
