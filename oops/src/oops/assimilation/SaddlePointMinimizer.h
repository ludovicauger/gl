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

#include <string>
#include <vector>

#include <boost/scoped_ptr.hpp>

#include "logger/Logger.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/ControlVariable.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/DualVector.h"
#include "oops/assimilation/FullGMRES.h"
#include "oops/assimilation/GMRESR.h"
#include "oops/assimilation/Minimizer.h"
//Eigen #include "oops/assimilation/SaddlePointLMPMatrix.h"
#include "oops/assimilation/SaddlePointMatrix.h"
#include "oops/assimilation/SaddlePointPrecondMatrix.h"
#include "oops/assimilation/SaddlePointVector.h"
#include "util/Config.h"
#include "util/asser1.h"

namespace oops {

/// SaddlePoint Minimizer
/*!
 * Implements the SaddlePoint algorithm.
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class SaddlePointMinimizer : public Minimizer<MODEL> {
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef ControlVariable<MODEL>     CtrlVar_;
  typedef CostFunction<MODEL>        CostFct_;
  typedef DualVector<MODEL>          Multipliers_;
//Eigen   typedef SaddlePointLMPMatrix<MODEL>  LMP_;

 public:
  const std::string classname() const {return "SaddlePointMinimizer";}
  SaddlePointMinimizer(const util::Config &, const CostFct_ & J): J_(J), gradJb_(0) {}
  ~SaddlePointMinimizer() {}
  CtrlInc_ * minimize(const util::Config &);

 private:
  const CostFct_ & J_;
  boost::scoped_ptr<CtrlInc_> gradJb_;
//Eigen  boost::scoped_ptr<LMP_> Pinv_;
  std::vector< SaddlePointVector<MODEL> > xyVEC_;
  std::vector< SaddlePointVector<MODEL> > pqVEC_;
};

// =============================================================================

template<typename MODEL>
ControlIncrement<MODEL> *
SaddlePointMinimizer<MODEL>::minimize(const util::Config & config) {
  int ninner = config.getInt("ninner");
  int gnreduc = config.getReal("gradient_norm_reduction");
//  if (gradJb_ == 0) gradJb_.reset(new CtrlInc_(J_.jb()));

  LOG(Trace) << "SaddlePointMinimizer: max iter = " << ninner <<
                ", requested norm reduction = " << gnreduc;

// Define saddle-point control vectors
  Multipliers_ * pdxx = new Multipliers_();
  pdxx->dx(new CtrlInc_(J_.jb()));
  for (unsigned jj = 0; jj < J_.nterms(); ++jj) {
    pdxx->append(J_.jterm(jj).newDualVector());
  }
  CtrlInc_ * tmp1 = new CtrlInc_(J_.jb());
  SaddlePointVector<MODEL> spdx(tmp1, pdxx);

// Compute RHS
  Multipliers_ * pdfg = new Multipliers_();
  CtrlInc_ * tmp3 = new CtrlInc_(J_.jb().getFirstGuess());
  pdfg->dx(tmp3);
  for (unsigned jj = 0; jj < J_.nterms(); ++jj) {
    boost::scoped_ptr<GeneralizedDepartures> ww(J_.jterm(jj).newGradientFG());
    pdfg->append(J_.jterm(jj).multiplyCovar(*ww));
  }
  CtrlInc_ * tmp2 = new CtrlInc_(J_.jb());
  SaddlePointVector<MODEL> rhs(tmp2, pdfg);
  rhs *= -1.0;

// Define the matrices
  SaddlePointMatrix<MODEL> A(J_);

// Inexact constraint preconditioner
  SaddlePointPrecondMatrix<MODEL> Pinv(J_);

// Initialize the limited memory preconditioner
//Eigen  if (!Pinv_.get()) {
//Eigen    Pinv_.reset(new LMP_(J_));
//Eigen  }

// Update the preconditioner
//Eigen  Pinv_->setup(xyVEC_, pqVEC_);

// Solve the linear system
//Eigen  double reduc = FullGMRES(spdx, rhs, A, Pinv, ninner, gnreduc, pqVEC_, xyVEC_);
  double reduc = GMRESR(spdx, rhs, A, Pinv, ninner, gnreduc);

  CtrlInc_ * dx = new CtrlInc_(spdx.dx());

  LOGS(Info, Test) << "SaddlePointMinimizer: reduction in residual norm = " << reduc;
  LOG(Info) << "SaddlePointMinimizer output" << *dx;

//  *gradJb_ = dx.lambda().dx();
//  *gradJb_ *= -1.0;

  return dx;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_SADDLEPOINTMINIMIZER_H_
