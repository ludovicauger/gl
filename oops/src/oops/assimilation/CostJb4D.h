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

#ifndef OOPS_ASSIMILATION_COSTJB4D_H_
#define OOPS_ASSIMILATION_COSTJB4D_H_

#include <string>
#include <vector>
#include <boost/ptr_container/ptr_vector.hpp>
#include <boost/scoped_ptr.hpp>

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

/// 4D Jb Cost Function
/*!
 * CostJb4D encapsulates the generalized four dimensional Jb term of
 * the 4D-Ens-Var cost function.
 */

template<typename MODEL> class CostJb4D : public CostJbBase<MODEL> {
  typedef typename MODEL::Increment             Increment_;
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef ControlVariable<MODEL>     CtrlVar_;

 public:
/// Construct \f$ J_b\f$.
  CostJb4D(const util::Config &, const Geometry &, const util::Duration &);

/// Destructor
  virtual ~CostJb4D() {}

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

/// First guess increment \f$x_0-x_b\f$.
  boost::scoped_ptr<CtrlInc_> dxFG_;

/// Gradient at first guess \f$ B^{-1}dxFG_ = B^{-1}(x-x_b)\f$.
  boost::scoped_ptr<CtrlInc_> gradFG_;
};

// =============================================================================

//  Generalized Jb Term of Cost Function
// -----------------------------------------------------------------------------

template<typename MODEL>
CostJb4D<MODEL>::CostJb4D(const util::Config & config, const Geometry & resol,
                          const util::Duration &)
  : CostJbBase<MODEL>(util::Config(config, "Background"), resol),
    B_(), dxFG_(), gradFG_()
{
// Create one row of blocks of the whole BMatrix, one object for each
// subwindow. Each object stands for all blocks in the same column of the B Matrix.
// It can be from any concrete class of ModelSpaceCovarianceBase,
// according to the configuration file.
  const util::Config covar(config, "Covariance");
  unsigned nbg = covar.getElementSize("covariance_time");
  LOG(Debug) << "There are " << this->getBackground().nsubwin()
             << " subwindows and " << nbg << " covariances.";
  ASSERT(this->getBackground().nsubwin() == nbg);

  for (unsigned jsub = 0; jsub < nbg; ++jsub) {
    const util::Config errConfig(covar, "covariance_time", jsub);
    B_.push_back(CovarianceFactory<MODEL>::create(errConfig, resol));
  }

  LOG(Trace) << "CostJb4D contructed.";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
double CostJb4D<MODEL>::evaluate(const CtrlVar_ & fg, const CtrlVar_ &) {
// dxFG_ is  x_0 - x_b
  LOG(Trace) << "CostJb4D:finalize: constructing FG-BG";
  dxFG_.reset(this->newIncrement());
  dxFG_->diff(fg, this->getBackground());
  LOG(Info) << "CostJb4D: FG-BG" << *dxFG_;

// gradFG_ is B^{-1} ( x_0 - x_b ) as estimated by the minimizer
  if (gradFG_ == 0) {
    gradFG_.reset(this->newIncrement());
    gradFG_->zero();
  }

  const double zjb = 0.5 * dot_product(*dxFG_, *gradFG_);
  LOGS(Info, Test) << "CostJb4D : Nonlinear Jb = " << zjb;
  return zjb;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb4D<MODEL>::linearize(const CtrlVar_ & fg, const Geometry & resol) {
  for (unsigned jsub = 0; jsub < B_.size(); ++jsub) {
    B_[jsub].linearize(fg[jsub], resol);
  }
}

// -----------------------------------------------------------------------------

template<typename MODEL>
ControlIncrement<MODEL> * CostJb4D<MODEL>::evaluateTL(const CtrlInc_ &,
                                                      const CtrlInc_ & bgns) const {
  CtrlInc_ * dx = new CtrlInc_(bgns);
  return dx;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
ControlIncrement<MODEL> * CostJb4D<MODEL>::evaluateAD(const CtrlInc_ &) const {
  CtrlInc_ * ends = this->newIncrement();
  ends->zeroAD();
  return ends;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb4D<MODEL>::updateGradient(const CtrlInc_ & di, const bool add) const {
  ASSERT(add == true);
  *gradFG_ += di;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb4D<MODEL>::Bmult(const CtrlInc_ & dxin, CtrlInc_ & dxout) const {
  for (unsigned k1 = 0; k1 < B_.size(); ++k1) {
    // Apply the line k1 of the whole B matrix to the ControlIncrement dxin
    // Result is the part of dxout at time k1
    dxout[k1].zero();
    Increment_ dout(dxout[k1]);
    for (unsigned k2 = 0; k2 < B_.size(); ++k2) {
      // Apply to increment at time k2 the block B_k1k2 of the whole B matrix.
      // We need an object B which is also at time k2
      // Result "dout" is an increment at time k1
      B_[k2].mult(dxin[k2], dout);
      dxout[k1] += dout;
    }
  }
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb4D<MODEL>::Bminv(const CtrlInc_ & dxin, CtrlInc_ & dxout) const {
  LOG(Warning) << "*** B inverse might not always exist ***";
  for (unsigned jsub = 0; jsub < B_.size(); ++jsub) {
    B_[jsub].inv_mult(dxin[jsub], dxout[jsub]);
  }
  LOG(Warning) << "*** B inverse might not always exist ***";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
ControlIncrement<MODEL> * CostJb4D<MODEL>::newIncrement() const {
  boost::ptr_vector<Increment_> incr4d;
  for (unsigned jsub = 0; jsub < B_.size(); ++jsub) {
    incr4d.push_back(B_[jsub].newIncrement());
  }

  CtrlInc_ * dx = new CtrlInc_(incr4d, util::Duration(0));
  return dx;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTJB4D_H_
