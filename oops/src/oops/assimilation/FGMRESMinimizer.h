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

#ifndef OOPS_ASSIMILATION_FGMRESMINIMIZER_H_
#define OOPS_ASSIMILATION_FGMRESMINIMIZER_H_

#include <string>

#include "oops/assimilation/BMatrix.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/HessianMatrix.h"
#include "oops/assimilation/FGMRES.h"
#include "oops/assimilation/PrimalMinimizer.h"

namespace oops {

/// FGMRES Minimizer
/*!
 * Implements the standard Preconditioned Conjugate Gradients algorithm.
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class FGMRESMinimizer : public PrimalMinimizer<MODEL> {
  typedef BMatrix<MODEL>             Bmat_;
  typedef CostFunction<MODEL>        CostFct_;
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef HessianMatrix<MODEL>       Hessian_;

 public:
  const std::string classname() const {return "FGMRESMinimizer";}
  FGMRESMinimizer(const util::Config &, const CostFct_ & J): PrimalMinimizer<MODEL>(J) {}
  ~FGMRESMinimizer() {}

 private:
  virtual double solve(CtrlInc_ &, const CtrlInc_ &,
                       const Hessian_ &, const Bmat_ &,
                       const int, const double);
};

// =============================================================================

template<typename MODEL>
double FGMRESMinimizer<MODEL>::solve(CtrlInc_ & dx, const CtrlInc_ & rhs,
                                  const Hessian_ & hessian, const Bmat_ & B,
                                  const int ninner, const double gnreduc) {
// Solve the linear system
  double reduc = FGMRES(dx, rhs, hessian, B, ninner, gnreduc);
  return reduc;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_FGMRESMINIMIZER_H_
