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

#include <memory>
#include <vector>
#include <boost/ptr_container/ptr_vector.hpp>
#include <boost/scoped_ptr.hpp>

#include "logger/Logger.h"
#include "oops/assimilation/CostJbState.h"
#include "oops/assimilation/Increment4D.h"
#include "oops/assimilation/State4D.h"
#include "oops/base/ModelSpaceCovarianceBase.h"
#include "util/Config.h"
#include "util/Duration.h"
#include "util/asser1.h"
#include "util/dot_product.h"

namespace oops {
  template<typename MODEL> class ControlIncrement;
  template<typename MODEL> class JqTerm;
  template<typename MODEL> class JqTermTL;
  template<typename MODEL> class JqTermAD;

// -----------------------------------------------------------------------------

/// 4D Jb Cost Function
/*!
 * CostJb4D encapsulates the generalized four dimensional Jb term of
 * the 4D-Ens-Var cost function.
 */

template<typename MODEL> class CostJb4D : public CostJbState<MODEL> {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::Increment             Increment_;
  typedef State4D<MODEL>             State4D_;
  typedef Increment4D<MODEL>         Increment4D_;
  typedef ControlIncrement<MODEL>    CtrlInc_;

 public:
/// Construct \f$ J_b\f$.
  CostJb4D(const util::Config &, const Geometry_ &, const util::Duration &);

/// Destructor
  virtual ~CostJb4D() {}

/// Empty Jq observer.
  JqTerm<MODEL> * initializeJq() const {return 0;}

/// Get increment from state (usually first guess).
  void computeIncrement(const State4D_ &, const State4D_ &, Increment4D_ &) const;

/// Linearize before the linear computations.
  void linearize(const State4D_ &, const Geometry_ &);

/// Add Jb gradient.
  void addGradient(const Increment4D_ &, Increment4D_ &, Increment4D_ &) const;

/// Empty TL Jq observer.
  JqTermTL<MODEL> * initializeJqTL() const {return 0;}

/// Empty AD Jq observer.
  JqTermAD<MODEL> * initializeJqAD(const Increment4D_ &) const {return 0;}

/// Multiply by \f$ B\f$ and \f$ B^{-1}\f$.
  void Bmult(const Increment4D_ &, Increment4D_ &) const;
  void Bminv(const Increment4D_ &, Increment4D_ &) const;

/// Create new increment (set to 0).
  std::auto_ptr<boost::ptr_vector<Increment_> > newStateIncrement() const;

 private:
  boost::ptr_vector< ModelSpaceCovarianceBase<MODEL> > B_;
};

// =============================================================================

//  Generalized Jb Term of Cost Function
// -----------------------------------------------------------------------------

template<typename MODEL>
CostJb4D<MODEL>::CostJb4D(const util::Config & config, const Geometry_ & resol,
                          const util::Duration &) : B_() {
// Create one row of blocks of the whole BMatrix, one object for each
// subwindow. Each object stands for all blocks in the same column of the B Matrix.
// It can be from any concrete class of ModelSpaceCovarianceBase,
// according to the configuration file.
  const util::Config covar(config, "Covariance");
  unsigned nbg = covar.getElementSize("covariance_time");

  for (unsigned jsub = 0; jsub < nbg; ++jsub) {
    const util::Config errConfig(covar, "covariance_time", jsub);
    B_.push_back(CovarianceFactory<MODEL>::create(errConfig, resol));
  }

  LOG(Trace) << "CostJb4D contructed.";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb4D<MODEL>::linearize(const State4D_ & fg, const Geometry_ & resol) {
  ASSERT(fg.checkStatesNumber(B_.size()));
  for (unsigned jsub = 0; jsub < B_.size(); ++jsub) {
    B_[jsub].linearize(fg[jsub], resol);
  }
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb4D<MODEL>::computeIncrement(const State4D_ & xb, const State4D_ & fg,
                                       Increment4D_ & dx) const {
  dx.diff(fg, xb);
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb4D<MODEL>::addGradient(const Increment4D_ & dxFG, Increment4D_ & grad,
                                  Increment4D_ & gradJb) const {
  grad += gradJb;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb4D<MODEL>::Bmult(const Increment4D_ & dxin, Increment4D_ & dxout) const {
  for (unsigned k1 = 0; k1 < B_.size(); ++k1) {
    // Apply the line k1 of the whole B matrix to the StateIncrement dxin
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
void CostJb4D<MODEL>::Bminv(const Increment4D_ & dxin, Increment4D_ & dxout) const {
  LOG(Warning) << "*** B inverse might not always exist ***";
  for (unsigned jsub = 0; jsub < B_.size(); ++jsub) {
    B_[jsub].inv_mult(dxin[jsub], dxout[jsub]);
  }
  LOG(Warning) << "*** B inverse might not always exist ***";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
std::auto_ptr<boost::ptr_vector<typename MODEL::Increment> >
CostJb4D<MODEL>::newStateIncrement() const {
  boost::ptr_vector<Increment_> incr4d;
  for (unsigned jsub = 0; jsub < B_.size(); ++jsub) {
    incr4d.push_back(B_[jsub].newIncrement());
  }
  return incr4d.release();
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTJB4D_H_
