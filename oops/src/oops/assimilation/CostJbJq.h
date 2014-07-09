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

#include <memory>
#include <boost/ptr_container/ptr_vector.hpp>
#include <boost/scoped_ptr.hpp>

#include "logger/Logger.h"
#include "oops/assimilation/CostJbState.h"
#include "oops/assimilation/Increment4D.h"
#include "oops/assimilation/JqTerm.h"
#include "oops/assimilation/JqTermTL.h"
#include "oops/assimilation/JqTermAD.h"
#include "oops/assimilation/State4D.h"
#include "oops/base/ModelSpaceCovarianceBase.h"
#include "util/Config.h"
#include "util/Duration.h"
#include "util/asser1.h"
#include "util/dot_product.h"

namespace oops {
  template<typename MODEL> class ControlIncrement;

// -----------------------------------------------------------------------------

/// Jb + Jq Cost Function
/*!
 * CostJbJq encapsulates the generalized Jb term of the cost weak
 * constraint 4D-Var function (ie Jb+Jq).
 */

template<typename MODEL> class CostJbJq : public CostJbState<MODEL> {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::Increment             Increment_;
  typedef State4D<MODEL>             State4D_;
  typedef Increment4D<MODEL>         Increment4D_;
  typedef ControlIncrement<MODEL>    CtrlInc_;

 public:
/// Construct \f$ J_b\f$.
  CostJbJq(const util::Config &, const Geometry_ &, const util::Duration &, const bool);

/// Destructor
  virtual ~CostJbJq() {}

/// Finalize \f$ J_q\f$ after the model run.
  JqTerm<MODEL> * initializeJq() const;

/// Get increment from state (usually first guess).
  void computeIncrement(const State4D_ &, const State4D_ &, Increment4D_ &) const;

/// Linearize before the linear computations.
  void linearize(const State4D_ &, const Geometry_ &);

/// Add Jb gradient.
  void addGradient(const Increment4D_ &, Increment4D_ &, Increment4D_ &) const;

/// Finalize \f$ J_q\f$ after the TL run.
  JqTermTL<MODEL> * initializeJqTL() const;

/// Initialize \f$ J_q\f$ forcing before the AD run.
  JqTermAD<MODEL> * initializeJqAD(const Increment4D_ &) const;

/// Multiply by \f$ B\f$ and \f$ B^{-1}\f$.
  void Bmult(const Increment4D_ &, Increment4D_ &) const;
  void Bminv(const Increment4D_ &, Increment4D_ &) const;

/// Create new increment (set to 0).
  std::auto_ptr<boost::ptr_vector<Increment_> > newStateIncrement() const;

 private:
  boost::ptr_vector< ModelSpaceCovarianceBase<MODEL> > B_;

  const util::Duration subwin_;
  const bool forcing_;
};

// =============================================================================

//  Generalized Jb Term of Cost Function
// -----------------------------------------------------------------------------

template<typename MODEL>
CostJbJq<MODEL>::CostJbJq(const util::Config & config, const Geometry_ & resol,
                          const util::Duration & len, const bool forcing)
  : B_(0), subwin_(len), forcing_(forcing)
{
  unsigned nbg = config.getElementSize("Covariance");
  LOG(Debug) << "There are " << nbg << " covariances.";

  for (unsigned jsub = 0; jsub < nbg; ++jsub) {
    const util::Config errConfig(config, "Covariance", jsub);
    B_.push_back(CovarianceFactory<MODEL>::create(errConfig, resol));
  }

  LOG(Trace) << "CostJbJq contructed.";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJbJq<MODEL>::linearize(const State4D_ & fg, const Geometry_ & resol) {
  ASSERT(fg.checkStatesNumber(B_.size()));
  for (unsigned jsub = 0; jsub < B_.size(); ++jsub) {
    B_[jsub].linearize(fg[jsub], resol);
  }
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJbJq<MODEL>::computeIncrement(const State4D_ & xb, const State4D_ & fg,
                                       Increment4D_ & dx) const {
// Compute x_0 - x_b for Jb
  dx[0].diff(fg[0], xb[0]);
  LOG(Info) << "CostJbJq: x_0 - x_b" << dx[0];
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJbJq<MODEL>::addGradient(const Increment4D_ & dxFG, Increment4D_ & grad,
                                  Increment4D_ & gradJb) const {
// Jb from pre-computed gradient
  grad[0] += gradJb[0];

// Compute and add Jq gradient Qi^{-1} ( x_i - M(x_{i-1}) )
  Increment4D_ gg(grad, false);
  for (unsigned jsub = 1; jsub < B_.size(); ++jsub) {
    B_[jsub].inv_mult(dxFG[jsub], gg[jsub]);
    grad[jsub] += gg[jsub];
  }
}

// -----------------------------------------------------------------------------

template<typename MODEL>
JqTerm<MODEL> * CostJbJq<MODEL>::initializeJq() const {
  return new JqTerm<MODEL>(B_.size());
}

// -----------------------------------------------------------------------------

template<typename MODEL>
JqTermTL<MODEL> * CostJbJq<MODEL>::initializeJqTL() const {
  JqTermTL<MODEL> * jqtl = 0;
  if (!forcing_) jqtl = new JqTermTL<MODEL>(B_.size());
  return jqtl;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
JqTermAD<MODEL> * CostJbJq<MODEL>::initializeJqAD(const Increment4D_ & dx) const {
  JqTermAD<MODEL> * jqad = 0;
  if (!forcing_) jqad = new JqTermAD<MODEL>(B_.size(), dx);
  return jqad;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJbJq<MODEL>::Bmult(const Increment4D_ & dxin, Increment4D_ & dxout) const {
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
void CostJbJq<MODEL>::Bminv(const Increment4D_ & dxin, Increment4D_ & dxout) const {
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
std::auto_ptr<boost::ptr_vector<typename MODEL::Increment> >
CostJbJq<MODEL>::newStateIncrement() const {
  boost::ptr_vector<Increment_> incr4d;
  for (unsigned jsub = 0; jsub < B_.size(); ++jsub) {
    incr4d.push_back(B_[jsub].newIncrement());
  }
  return incr4d.release();
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTJBJQ_H_
