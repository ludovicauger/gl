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

#ifndef OOPS_ASSIMILATION_SADDLEPOINTMINIMIZER_H_
#define OOPS_ASSIMILATION_SADDLEPOINTMINIMIZER_H_

#include <boost/scoped_ptr.hpp>

#include "logger/Logger.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/DualVector.h"
#include "oops/assimilation/GMRESR.h"
#include "oops/assimilation/Minimizer.h"
#include "oops/assimilation/SaddlePointMatrix.h"
#include "oops/assimilation/SaddlePointPrecondMatrix.h"
#include "oops/assimilation/SaddlePointVector.h"
#include "util/Config.h"
#include "util/asser1.h"

namespace util {
  class Config;
}

namespace oops {

/// SaddlePoint Minimizer
/*!
 * Implements the SaddlePoint algorithm.
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class SaddlePointMinimizer : public Minimizer<MODEL> {
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef CostFunction<MODEL>        CostFct_;
  typedef DualVector<MODEL>          Multipliers_;

 public:
  SaddlePointMinimizer() {}
  ~SaddlePointMinimizer() {}
  void minimize(const CostFct_ &, CtrlInc_ &, const util::Config &);
};

// =============================================================================

template<typename MODEL>
void SaddlePointMinimizer<MODEL>::minimize(const CostFct_ & J, CtrlInc_ & dx,
                                           const util::Config & config) {
  int ninner = config.getInt("ninner");
  int gnreduc = config.getReal("gradient_norm_reduction");

  LOG(Trace) << "SaddlePointMinimizer: max iter = " << ninner <<
                ", requested norm reduction = " << gnreduc;

// Define saddle-point control vectors
  Multipliers_ * pdxx = new Multipliers_();
  pdxx->dx(J.jb().newIncrement());
  for (unsigned jj = 0; jj < J.nterms(); ++jj) {
    pdxx->append(J.jterm(jj).newDualVector());
  }
  CtrlInc_ * tmp1 = J.jb().newIncrement();
  SaddlePointVector<MODEL> xx(tmp1, pdxx);

// Compute RHS
  Multipliers_ * pdfg = new Multipliers_();
  CtrlInc_ * tmp3 = new CtrlInc_(J.jb().getFirstGuess());
  pdfg->dx(tmp3);
  for (unsigned jj = 0; jj < J.nterms(); ++jj) {
    boost::scoped_ptr<GeneralizedDepartures> ww(J.jterm(jj).newGradientFG());
    pdfg->append(J.jterm(jj).CovarMult(*ww));
  }
  CtrlInc_ * tmp2 = J.jb().newIncrement();
  SaddlePointVector<MODEL> rhs(tmp2, pdfg);
  rhs *= -1.0;

// Define the matrices
  SaddlePointMatrix<MODEL> A(J);
  SaddlePointPrecondMatrix<MODEL> Pinv(J);

// Solve the linear system
  double reduc = GMRESR(xx, rhs, A, Pinv, ninner, gnreduc);

  LOG(Info) << "SaddlePointMinimizer reduction in residual norm = " << reduc;

// Recover final gradient and solution
  dx = xx.lambda().dx();
  dx *= -1.0;
  J.jb().updateGradient(dx, false);
  dx = xx.dx();
  LOG(Info) << "SaddlePointMinimizer output" << dx;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_SADDLEPOINTMINIMIZER_H_
