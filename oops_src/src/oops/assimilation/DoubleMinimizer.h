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

#ifndef OOPS_ASSIMILATION_DOUBLEMINIMIZER_H_
#define OOPS_ASSIMILATION_DOUBLEMINIMIZER_H_

#include <string>

#include <boost/scoped_ptr.hpp>

#include "util/Logger.h"
#include "oops/assimilation/BMatrix.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/ControlVariable.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/HtRinvHMatrix.h"
#include "oops/assimilation/Minimizer.h"
#include "eckit/config/Configuration.h"
#include "util/dot_product.h"

namespace oops {

/// Double Minimizer
/*!
 * DoubleMinimizer is the base class for all minimizers that use \f$ B\f$ to
 * precondition the variational minimisation problem and use the auxiliary
 * variable \f$ \hat{x}=B^{-1}x\f$ and to update it in parallel to \f$ x\f$.
 * \f$ J_b\f$ is then computed as \f$ x^T\hat{x}\f$ eliminating the need for
 * \f$ B^{-1}\f$ or \f$ B^{1/2}\f$.
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class DoubleMinimizer : public Minimizer<MODEL> {
  typedef CostFunction<MODEL>        CostFct_;
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef ControlVariable<MODEL>     CtrlVar_;
  typedef BMatrix<MODEL>             Bmat_;
  typedef HtRinvHMatrix<MODEL>       HtRinvH_;
  typedef Minimizer<MODEL>           Minimizer_;

 public:
  explicit DoubleMinimizer(const CostFct_ & J): Minimizer_(J), J_(J), gradJb_(0) {}
  ~DoubleMinimizer() {}
  CtrlInc_ * doMinimize(const eckit::Configuration &);
  virtual const std::string classname() const =0;

 private:
  virtual double solve(CtrlInc_ &, CtrlInc_ &, CtrlInc_ &, const Bmat_ &,
                       const HtRinvH_ &, const int, const double) =0;

  const CostFct_ & J_;
  boost::scoped_ptr<CtrlInc_> gradJb_;
};

// =============================================================================

template<typename MODEL>
ControlIncrement<MODEL> * DoubleMinimizer<MODEL>::doMinimize(const eckit::Configuration & config) {
  int ninner = config.getInt("ninner");
  double gnreduc = config.getDouble("gradient_norm_reduction");
  if (gradJb_ == 0) gradJb_.reset(new CtrlInc_(J_.jb()));

  Log::trace() << classname() << ": max iter = " << ninner <<
                ", requested norm reduction = " << gnreduc;

// Define the matrices
  const Bmat_ B(J_);
  const HtRinvH_ HtRinvH(J_);

// Compute RHS
  CtrlInc_ rhs(J_.jb());
  J_.computeGradientFG(rhs);

  double prhs = dot_product(rhs, rhs);
  Log::info() << "DOT_PROD_RHS= " << std::setprecision(20) << prhs;

  J_.jb().addGradientFG(rhs, *gradJb_);
  rhs *= -1.0;
  Log::info() << classname() << " rhs" << rhs;

// Define minimisation starting point
  CtrlInc_ dh(J_.jb());
  CtrlInc_ * dx = new CtrlInc_(J_.jb());

// Solve the linear system
  double reduc = this->solve(*dx, dh, rhs, B, HtRinvH, ninner, gnreduc);

  Log::info() << classname() << ": reduction in residual norm = " << reduc;
  Log::info() << classname() << " output" << *dx;

// Update gradient Jb
  *gradJb_ += dh;

  return dx;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_DOUBLEMINIMIZER_H_
