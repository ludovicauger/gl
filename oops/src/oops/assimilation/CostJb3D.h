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

#ifndef OOPS_ASSIMILATION_COSTJB3D_H_
#define OOPS_ASSIMILATION_COSTJB3D_H_

#include <memory>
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

/// Jb Cost Function
/*!
 * The CostJb3D encapsulates the Jb term of the cost function for a
 * 3 dimensional background.
 *
 * This class is not really necessary since it is only a special
 * case of the more general CostJbJq weak constraint term
 * with one sub-window. It is provided for readability.
 */

template<typename MODEL> class CostJb3D : public CostJbState<MODEL> {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::Increment             Increment_;
  typedef State4D<MODEL>             State4D_;
  typedef Increment4D<MODEL>         Increment4D_;
  typedef ControlIncrement<MODEL>    CtrlInc_;

 public:
/// Construct \f$ J_b\f$.
  CostJb3D(const util::Config &, const Geometry_ &, const util::Duration &);

/// Destructor
  virtual ~CostJb3D() {}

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
  boost::scoped_ptr< ModelSpaceCovarianceBase<MODEL> > B_;
  const util::Duration winLength_;
};

// =============================================================================

//  Jb Term of Cost Function
// -----------------------------------------------------------------------------

template<typename MODEL>
CostJb3D<MODEL>::CostJb3D(const util::Config & config, const Geometry_ & resol,
                          const util::Duration & len)
  : B_(CovarianceFactory<MODEL>::create(util::Config(config, "Covariance"), resol)),
    winLength_(len)
{
  LOG(Trace) << "CostJb3D constructed.";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb3D<MODEL>::linearize(const State4D_ & fg, const Geometry_ & resol) {
  ASSERT(fg.checkStatesNumber(1));
  B_->linearize(fg[0], resol);
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb3D<MODEL>::computeIncrement(const State4D_ & xb, const State4D_ & fg,
                                       Increment4D_ & dx) const {
  dx.diff(fg, xb);
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb3D<MODEL>::addGradient(const Increment4D_ & dxFG, Increment4D_ & grad,
                                  Increment4D_ & gradJb) const {
  grad += gradJb;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb3D<MODEL>::Bmult(const Increment4D_ & dxin, Increment4D_ & dxout) const {
  B_->mult(dxin[0], dxout[0]);
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJb3D<MODEL>::Bminv(const Increment4D_ & dxin, Increment4D_ & dxout) const {
  LOG(Warning) << "*** B inverse might not always exist ***";
  B_->inv_mult(dxin[0], dxout[0]);
  LOG(Warning) << "*** B inverse might not always exist ***";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
std::auto_ptr<boost::ptr_vector<typename MODEL::Increment> >
CostJb3D<MODEL>::newStateIncrement() const {
  boost::ptr_vector<Increment_> incr;
  incr.push_back(B_->newIncrement());
  return incr.release();
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTJB3D_H_
