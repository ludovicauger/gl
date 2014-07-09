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

#ifndef OOPS_ASSIMILATION_IPCGMINIMIZER_H_
#define OOPS_ASSIMILATION_IPCGMINIMIZER_H_

#include <string>

#include "oops/assimilation/BMatrix.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/HessianMatrix.h"
#include "oops/assimilation/IPCG.h"
#include "oops/assimilation/PrimalMinimizer.h"

namespace oops {

/// IPCG Minimizer
/*!
 * Implements the Golub-Ye Inexact-Preconditioned Conjugate Gradients algorithm.
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class IPCGMinimizer : public PrimalMinimizer<MODEL> {
  typedef BMatrix<MODEL>             Bmat_;
  typedef CostFunction<MODEL>        CostFct_;
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef HessianMatrix<MODEL>       Hessian_;

 public:
  const std::string classname() const {return "IPCGMinimizer";}
  IPCGMinimizer(const util::Config &, const CostFct_ & J): PrimalMinimizer<MODEL>(J) {}
  ~IPCGMinimizer() {}

 private:
  virtual double solve(CtrlInc_ &, const CtrlInc_ &,
                       const Hessian_ &, const Bmat_ &,
                       const int, const double);
};

// =============================================================================

template<typename MODEL>
double IPCGMinimizer<MODEL>::solve(CtrlInc_ & dx, const CtrlInc_ & rhs,
                                   const Hessian_ & hessian, const Bmat_ & B,
                                   const int ninner, const double gnreduc) {
// Solve the linear system
  double reduc = IPCG(dx, rhs, hessian, B, ninner, gnreduc);
  return reduc;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_IPCGMINIMIZER_H_
