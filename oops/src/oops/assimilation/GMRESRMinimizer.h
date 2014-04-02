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

#ifndef OOPS_ASSIMILATION_GMRESRMINIMIZER_H_
#define OOPS_ASSIMILATION_GMRESRMINIMIZER_H_

#include <boost/scoped_ptr.hpp>

#include "logger/Logger.h"
#include "oops/assimilation/BMatrix.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/GMRESR.h"
#include "oops/assimilation/HessianMatrix.h"
#include "oops/assimilation/Minimizer.h"
#include "util/Config.h"
#include "util/asser1.h"

namespace util {
  class Config;
}

namespace oops {

/// GMRESR Minimizer
/*!
 * Implements the GMRESR algorithm.
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class GMRESRMinimizer : public Minimizer<MODEL> {
  typedef CostFunction<MODEL>        CostFct_;
  typedef ControlIncrement<MODEL>    CtrlInc_;

 public:
  GMRESRMinimizer() {}
  ~GMRESRMinimizer() {}
  void minimize(const CostFct_ &, CtrlInc_ &, const util::Config &);
};

// =============================================================================

template<typename MODEL>
void GMRESRMinimizer<MODEL>::minimize(const CostFct_ & J, CtrlInc_ & dx,
                                      const util::Config & config) {
  int ninner = config.getInt("ninner");
  double gnreduc = config.getReal("gradient_norm_reduction");

  LOG(Trace) << "GMRESRMinimizer: max iter = " << ninner
             << ", requested norm reduction = " << gnreduc;

  dx.zero();
  LOG(Info) << "GMRESRMinimizer input" << dx;

// Compute RHS
  CtrlInc_ rhs = J.getGradientFG();
  rhs *= -1.0;
  LOG(Info) << "GMRESRMinimizer rhs" << rhs;

// Define the matrices
  HessianMatrix<MODEL> hessian(J);
  BMatrix<MODEL> B(J);

// Solve the linear system
  double reduc = GMRESR(dx, rhs, hessian, B, ninner, gnreduc);

  LOG(Info) << "GMRESRMinimizer reduction in residual norm = " << reduc;

  CtrlInc_ di(dx);
  J.jb().Bminv(dx, di);
  J.jb().updateGradient(di);
  LOG(Info) << "GMRESRMinimizer output" << dx;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_GMRESRMINIMIZER_H_
