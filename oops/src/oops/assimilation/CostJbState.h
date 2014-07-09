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

#ifndef OOPS_ASSIMILATION_COSTJBSTATE_H_
#define OOPS_ASSIMILATION_COSTJBSTATE_H_

#include <memory>
#include <boost/noncopyable.hpp>
#include <boost/ptr_container/ptr_vector.hpp>

namespace util {
  class Duration;
}

namespace oops {

// Forward declaration
  template<typename MODEL> class ControlIncrement;
  template<typename MODEL> class Increment4D;
  template<typename MODEL> class State4D;
  template<typename MODEL> class JqTerm;
  template<typename MODEL> class JqTermTL;
  template<typename MODEL> class JqTermAD;

// -----------------------------------------------------------------------------

/// Jb Cost Function Base Class
/*!
 * The CostJbState is the base class for the Jb term corresponding to the
 * state part (3D or 4D) of the control variable.
 */

template<typename MODEL> class CostJbState : private boost::noncopyable {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::Increment             Increment_;
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef State4D<MODEL>             State4D_;
  typedef Increment4D<MODEL>         Increment4D_;

 public:
/// Constructor
  CostJbState() {}

/// Destructor
  virtual ~CostJbState() {}

/// Initialize Jq computations if needed.
  virtual JqTerm<MODEL> * initializeJq() const =0;

/// Get increment from state (usually first guess).
  virtual void computeIncrement(const State4D_ &, const State4D_ &,
                                Increment4D_ &) const =0;

/// Linearize before the linear computations.
  virtual void linearize(const State4D_ &, const Geometry_ &) =0;

/// Add Jb gradient.
  virtual void addGradient(const Increment4D_ &, Increment4D_ &, Increment4D_ &) const =0;

/// Finalize \f$ J_b\f$ after the TL run.
  virtual JqTermTL<MODEL> * initializeJqTL() const =0;

/// Initialize \f$ J_b\f$ before the AD run.
  virtual JqTermAD<MODEL> * initializeJqAD(const Increment4D_ &) const =0;

/// Multiply by \f$ B\f$ and \f$ B^{-1}\f$.
  virtual void Bmult(const Increment4D_ &, Increment4D_ &) const =0;
  virtual void Bminv(const Increment4D_ &, Increment4D_ &) const =0;

/// Create new increment (set to 0).
  virtual std::auto_ptr<boost::ptr_vector<Increment_> > newStateIncrement() const =0;
};

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTJBSTATE_H_
